"""Standard serial batch SPOD using PySPOD."""

from __future__ import annotations

import contextlib
import io
import tempfile
import warnings
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from pyspod.spod.standard import Standard

from fluidmodes.preprocessing import require_variation, subtract_temporal_mean
from fluidmodes.snapshots import SnapshotData, uniform_time_step


@dataclass(frozen=True)
class SPODResult:
    """Results of standard one-sided SPOD for a real snapshot matrix.

    ``eigenvalues`` has shape ``(n_frequency, n_blocks)`` and retains all
    blocks so the full spectral energy distribution is always available.
    They follow PySPOD's scaling, in squared data units, and are not power
    spectral densities: a structure ``A * phi * cos(2 pi f t)`` with a
    unit-norm spatial pattern ``phi`` at a resolved frequency ``f`` gives an
    eigenvalue of about ``A**2 / 2`` for ``0 < f < f_Nyquist``, and of about
    ``A**2`` at ``f = 0`` and at the Nyquist frequency, which PySPOD does not
    double. Spectral leakage changes this slightly, most for small blocks and
    frequencies near zero or the Nyquist frequency.
    ``modes`` has shape ``(n_frequency, n_dof, n_modes_saved)`` where
    ``n_modes_saved <= min(n_blocks, n_dof)``; modes are complex and have an
    arbitrary global phase at each frequency. A saved mode whose eigenvalue is
    at round-off level, ``lambda_k <= max(n_dof, n_blocks) * eps * lambda_1``
    at the same frequency, has zero energy and no defined shape; it is stored
    as NaN, as is any mode that PySPOD returns with non-finite values.
    ``time_step`` is the spacing of the time values (see
    ``uniform_time_step``), which sets the frequencies. ``mean`` is ``None``
    when long-time mean subtraction was disabled.
    """

    frequencies: NDArray[np.float64]
    eigenvalues: NDArray[np.float64]
    modes: NDArray[np.complex128]
    block_size: int
    overlap: float
    n_blocks: int
    time_step: float
    mean: NDArray[np.float64] | None
    spatial_shape: tuple[int, ...] | None


def compute_spod(
    data: SnapshotData,
    *,
    block_size: int,
    overlap: float = 0.5,
    modes: int = 1,
    subtract_mean: bool = True,
) -> SPODResult:
    """Compute one-sided standard SPOD of uniformly sampled real snapshots.

    ``block_size`` is the even number of snapshots in each Welch block, giving
    frequency resolution ``1 / (block_size * dt)``. A Hamming window reduces
    block-edge leakage. FluidModes analyzes fluctuations about the long-time
    mean by default. It converts its column-per-snapshot ``X[n_dof, n_time]``
    convention to PySPOD's time-first, single-variable layout; real input
    produces a one-sided non-negative frequency spectrum.
    """
    if not isinstance(subtract_mean, (bool, np.bool_)):
        raise ValueError("subtract_mean must be a boolean.")

    time_step = uniform_time_step(data.t, analysis_name="SPOD")
    n_blocks = _validate_spectral_settings(data.t.size, data.X.shape[0], block_size, overlap, modes)
    require_variation(data, subtract_mean=bool(subtract_mean), analysis_name="SPOD")

    if subtract_mean:
        # PySPOD removes this long-time mean internally; retain it for output
        # without centering the same snapshots a second time.
        mean = subtract_temporal_mean(data).mean
        mean_type = "longtime"
    else:
        mean = None
        mean_type = "zero"

    # PySPOD takes time first and a trailing variable dimension. Preserve image
    # dimensions when available; tabular data has one spatial dimension.
    if data.spatial_shape is not None and len(data.spatial_shape) == 2:
        backend_data = data.X.T.reshape((data.t.size, *data.spatial_shape, 1))
        n_space_dims = 2
    else:
        backend_data = data.X.T[..., None]
        n_space_dims = 1

    # FluidModes exposes overlap as a fraction, while PySPOD expects a percent.
    overlap_percent = 100.0 * float(overlap)
    # PySPOD persists standard-SPOD modes to disk. Read the required modes
    # back from isolated temporary storage and return FluidModes' convention.
    with tempfile.TemporaryDirectory(prefix="fluidmodes-spod-") as temporary_directory:
        # Standard PySPOD uses its Hamming window when no window is supplied.
        # ``weights=None`` selects uniform spatial weighting; ``comm=None`` is
        # the serial execution path.
        params = {
            "n_dft": int(block_size),
            "time_step": time_step,
            "n_space_dims": n_space_dims,
            "n_variables": 1,
            "overlap": overlap_percent,
            "mean_type": mean_type,
            "fullspectrum": False,
            "normalize_weights": False,
            "normalize_data": False,
            "n_modes_save": int(modes),
            "dtype": "double",
            "savedir": temporary_directory,
            "savefreq_disk": True,
        }
        with warnings.catch_warnings(), contextlib.redirect_stdout(io.StringIO()):
            warnings.filterwarnings(
                "ignore",
                message="No mean subtracted. Consider using longtime mean.",
                category=UserWarning,
                module="pyspod.spod.base",
            )
            warnings.filterwarnings(
                "ignore",
                message="Parameter `weights` not equal to a `numpy.ndarray`.Using default uniform weighting",
                category=UserWarning,
                module="pyspod.spod.base",
            )
            warnings.filterwarnings(
                "ignore",
                message="invalid value encountered in sqrt",
                category=RuntimeWarning,
                module="pyspod.spod.standard",
            )
            model = Standard(params=params, weights=None, comm=None).fit([backend_data])
        # The settings were validated with FluidModes' block count; PySPOD must have used the same.
        if model.n_blocks != n_blocks:
            raise RuntimeError(
                f"PySPOD used {model.n_blocks} blocks, but FluidModes expected {n_blocks}; "
                "their block-count calculations disagree."
            )

        frequencies = np.asarray(model.freq, dtype=float)
        eigenvalues = np.asarray(model.eigs, dtype=float)
        saved_modes = np.empty((frequencies.size, data.X.shape[0], int(modes)), dtype=complex)
        for frequency_index in range(frequencies.size):
            # PySPOD returns a memory map of a file in the temporary directory. Copy it without
            # keeping a reference: Windows cannot remove the directory while a file is mapped.
            # The reshape flattens the spatial dimensions back to FluidModes' DOF row ordering.
            saved_modes[frequency_index] = np.reshape(
                model.get_modes_at_freq(frequency_index), (data.X.shape[0], int(modes))
            )

    # PySPOD returns NaN or round-off noise for modes without energy; mark all of them NaN. PySPOD
    # forms the n_blocks x n_blocks SPOD matrix from inner products of length n_dof, so eigenvalues
    # below max(n_dof, n_blocks) * eps * lambda_1, the round-off bound of those inner products and of
    # the eigenvalue problem, cannot be told apart from zero.
    tolerance = max(data.X.shape[0], n_blocks) * np.finfo(float).eps * eigenvalues[:, :1]
    undefined = (eigenvalues[:, : int(modes)] <= tolerance) | ~np.isfinite(saved_modes).all(axis=1)
    saved_modes = np.where(undefined[:, None, :], np.nan, saved_modes)

    return SPODResult(
        frequencies=frequencies,
        eigenvalues=eigenvalues,
        modes=saved_modes,
        block_size=int(block_size),
        overlap=float(overlap),
        n_blocks=n_blocks,
        time_step=time_step,
        mean=mean,
        spatial_shape=data.spatial_shape,
    )


def nearest_frequency_index(frequencies: NDArray[np.float64], frequency: float) -> int:
    """Return the index of the resolved frequency nearest to ``frequency`` (the lower one on a tie)."""
    return int(np.argmin(np.abs(frequencies - frequency)))


def _compute_n_overlap(block_size: int, overlap: float) -> int:
    """Return the number of snapshots shared by consecutive blocks, as PySPOD computes it."""
    # Repeat PySPOD's percent-based expression, so that both always agree: in floating point,
    # ceil(block_size * overlap) can round differently (block 20, overlap 0.55).
    return int(np.ceil(block_size * (100.0 * overlap) / 100))


def _compute_n_blocks(n_snapshots: int, block_size: int, overlap: float) -> int:
    """Return the number of Welch blocks for validated integer block_size and float overlap."""
    n_overlap = _compute_n_overlap(block_size, overlap)
    return (n_snapshots - n_overlap) // (block_size - n_overlap)


def _validate_spectral_settings(
    n_snapshots: int, n_dof: int, block_size: int, overlap: float, modes: int
) -> int:
    if not isinstance(block_size, (int, np.integer)) or isinstance(block_size, (bool, np.bool_)):
        raise ValueError("SPOD block size must be an integer.")
    if block_size < 4:
        raise ValueError("SPOD block size must be at least 4 snapshots.")
    # For real data, PySPOD 2.0 doubles the eigenvalues at every frequency except the first and the
    # last. For an odd block size, the last frequency lies below the Nyquist frequency and has a
    # negative-frequency counterpart, so it should be doubled as well.
    if block_size % 2:
        raise ValueError(
            f"SPOD block size must be even, but {block_size} was given: for odd block sizes, PySPOD "
            "scales the eigenvalues at the highest resolved frequency incorrectly."
        )
    if block_size > n_snapshots:
        raise ValueError("SPOD block size must not exceed the available number of snapshots.")
    if not isinstance(overlap, (int, float, np.integer, np.floating)) or isinstance(overlap, (bool, np.bool_)):
        raise ValueError("SPOD overlap must be a fraction from 0 (inclusive) to 1 (exclusive).")
    overlap_fraction = float(overlap)
    if not np.isfinite(overlap_fraction) or not 0.0 <= overlap_fraction < 1.0:
        raise ValueError("SPOD overlap must be a fraction from 0 (inclusive) to 1 (exclusive).")
    if _compute_n_overlap(int(block_size), overlap_fraction) >= block_size:
        raise ValueError(
            f"SPOD overlap {overlap_fraction:g} is too large for block size {block_size}: consecutive "
            f"blocks would share all {block_size} snapshots. Reduce the overlap so that they share at "
            f"most {block_size - 1}."
        )
    n_blocks = _compute_n_blocks(n_snapshots, int(block_size), overlap_fraction)
    if n_blocks < 2:
        raise ValueError("SPOD block size and overlap must produce at least two blocks.")
    if not isinstance(modes, (int, np.integer)) or isinstance(modes, (bool, np.bool_)):
        raise ValueError("Number of SPOD modes must be an integer.")
    # At each frequency, the SPOD matrix has rank at most min(n_blocks, n_dof); further modes carry
    # no energy.
    max_modes = min(n_blocks, n_dof)
    if modes < 1 or modes > max_modes:
        raise ValueError(
            f"Number of SPOD modes must be between 1 and {max_modes}, the smaller of the "
            f"number of blocks ({n_blocks}) and degrees of freedom ({n_dof})."
        )
    return n_blocks
