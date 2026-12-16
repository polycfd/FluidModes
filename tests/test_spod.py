import numpy as np
import pytest

import fluidmodes.spod as spod_module
from manufactured import make_spod_case
from fluidmodes.snapshots import SnapshotData
from fluidmodes.spod import compute_spod
from fluidmodes.spod_plots import plot_eigenvalue_spectrum, plot_spatial_mode


def complex_mode_correlation(reference: np.ndarray, recovered: np.ndarray) -> float:
    """Return the normalized inner-product magnitude for complex SPOD modes.

    A complex mode has arbitrary global phase, so its phase-invariant overlap
    with a reference mode is the magnitude of the normalized inner product.
    """
    return float(
        abs(np.vdot(reference, recovered))
        / (np.linalg.norm(reference) * np.linalg.norm(recovered))
    )


def test_spod_recovers_the_manufactured_spectrum_and_coherent_modes() -> None:
    case = make_spod_case()
    block_size = 100
    time_step = 0.01
    frequencies = np.array([5.0, 12.0])
    frequency_resolution = 1.0 / (block_size * time_step)

    assert case.data.t[1] - case.data.t[0] == time_step
    assert np.allclose(case.frequencies, frequencies)
    assert frequency_resolution == 1.0

    result = compute_spod(case.data, block_size=block_size)

    assert result.time_step == time_step
    assert result.n_blocks == 3
    assert result.eigenvalues.shape == (51, 3)
    assert result.modes.shape == (51, 16, 1)
    assert np.allclose(result.frequencies, np.arange(51, dtype=float))
    assert np.all(np.diff(result.eigenvalues, axis=1) <= 1e-14)
    assert np.allclose(result.mean, np.mean(case.data.X, axis=1))

    expected_indices = np.rint(frequencies / frequency_resolution).astype(int)
    peak_indices = np.argsort(result.eigenvalues[:, 0])[-2:]
    assert np.array_equal(np.sort(peak_indices), expected_indices)
    assert np.allclose(result.frequencies[expected_indices], frequencies)

    for frequency_index, reference_mode in zip(expected_indices, case.spatial_modes.T, strict=True):
        recovered_mode = result.modes[frequency_index, :, 0]
        assert complex_mode_correlation(reference_mode, recovered_mode) > 0.99


def test_spod_mean_subtraction_can_be_disabled() -> None:
    case = make_spod_case()
    offset_data = SnapshotData(X=case.data.X + 2.0, t=case.data.t)

    centered = compute_spod(offset_data, block_size=100)
    raw = compute_spod(offset_data, block_size=100, subtract_mean=False)

    assert np.allclose(centered.mean, np.mean(offset_data.X, axis=1))
    assert raw.mean is None


def test_spod_rejects_nonuniform_time_and_invalid_spectral_settings() -> None:
    case = make_spod_case()
    nonuniform = SnapshotData(X=case.data.X[:, :4], t=[0.0, 0.1, 0.2, 0.4])
    with pytest.raises(ValueError, match="uniformly sampled"):
        compute_spod(nonuniform, block_size=4)

    for block_size in (3, 202, 4.5, True):
        with pytest.raises(ValueError, match="block size"):
            compute_spod(case.data, block_size=block_size)  # type: ignore[arg-type]
    with pytest.raises(ValueError, match="block size must be even"):
        compute_spod(case.data, block_size=99)
    for overlap in (-0.1, 1.0, float("nan"), True):
        with pytest.raises(ValueError, match="overlap"):
            compute_spod(case.data, block_size=100, overlap=overlap)  # type: ignore[arg-type]
    for block_size, overlap in ((4, 0.8), (100, 0.995)):
        with pytest.raises(ValueError, match="would share all"):
            compute_spod(case.data, block_size=block_size, overlap=overlap)
    with pytest.raises(ValueError, match="at least two blocks"):
        compute_spod(case.data, block_size=150, overlap=0.0)
    for modes in (0, 4, 1.5, True):
        with pytest.raises(ValueError, match="SPOD modes"):
            compute_spod(case.data, block_size=100, modes=modes)  # type: ignore[arg-type]


def test_spod_block_count_matches_the_blocks_pyspod_uses() -> None:
    # 20 * 0.55 is 11.0, but PySPOD's 20 * 55.00000000000001 / 100 is 11.000000000000002, so
    # consecutive blocks share 12 snapshots: (100 - 12) // (20 - 12) = 11 blocks.
    data = SnapshotData(X=np.random.default_rng(0).standard_normal((5, 100)), t=np.arange(100) * 0.1)

    result = compute_spod(data, block_size=20, overlap=0.55)

    assert result.n_blocks == 11
    assert result.eigenvalues.shape[1] == 11


def test_spod_rejects_settings_that_give_pyspod_only_one_block() -> None:
    # 150 * 0.34 is 51.00000000000001 (52 shared snapshots, 2 blocks), but PySPOD's
    # 150 * 34.0 / 100 is 51.0 (51 shared snapshots, 1 block).
    data = SnapshotData(X=np.random.default_rng(0).standard_normal((5, 248)), t=np.arange(248) * 0.1)

    with pytest.raises(ValueError, match="at least two blocks"):
        compute_spod(data, block_size=150, overlap=0.34)


def test_spod_accepts_the_largest_overlap_that_leaves_one_new_snapshot() -> None:
    # Blocks of 4 snapshots with overlap 0.75 share 3 snapshots, so each block adds one:
    # (200 - 3) // (4 - 3) = 197 blocks.
    result = compute_spod(make_spod_case().data, block_size=4, overlap=0.75)

    assert result.n_blocks == result.eigenvalues.shape[1] == 197


def test_spod_applies_the_zero_energy_rule_to_pyspod_output() -> None:
    # The noise-free manufactured field contains only two spatial structures, so mode 3 has zero
    # energy in exact arithmetic. PySPOD returns round-off values instead and may itself return such
    # a mode as NaN; the assertions do not depend on the size of that round-off.
    result = compute_spod(make_spod_case().data, block_size=100, modes=3)

    leading = result.eigenvalues[:, 0]
    assert np.all(result.eigenvalues[:, 2] <= 1e-10 * leading)
    # Modes 1 and 2 carry real energy at every frequency.
    assert np.isfinite(result.modes[:, :, :2]).all()
    # Every saved mode is either entirely NaN or entirely finite, and every mode at or below the
    # tolerance (16 degrees of freedom, 3 blocks) is NaN.
    nan_modes = np.isnan(result.modes).all(axis=1)
    assert np.array_equal(nan_modes, ~np.isfinite(result.modes).all(axis=1))
    tolerance = 16 * np.finfo(float).eps * leading[:, None]
    assert np.all(nan_modes[result.eigenvalues[:, :3] <= tolerance])


def test_spod_stores_modes_without_energy_as_nan(monkeypatch) -> None:
    # The SPOD rule needs eigenvalues on both sides of its tolerance, which real data cannot
    # guarantee, so this stand-in for PySPOD returns chosen values. With 16 degrees of freedom,
    # 3 blocks, and a leading eigenvalue of 1, the tolerance is max(16, 3) * eps = 16 * eps.
    tolerance = 16 * np.finfo(float).eps
    eigenvalues = np.array(
        [
            [1.0, 0.5, 0.9 * tolerance],  # below the tolerance: mode 3 has zero energy
            [1.0, 0.5, tolerance],  # at the tolerance: mode 3 has zero energy
            [1.0, 0.5, 1.1 * tolerance],  # above the tolerance: mode 3 is kept
            # Negative values: PySPOD 2.0 reports magnitudes, but the rule must not rely on that.
            [1.0, -1e-17, -2e-17],
            # PySPOD returns mode 2 with NaN values, as it does for a negative round-off eigenvalue.
            [2.0, 1.0, 0.5],
        ]
    )

    class ChosenOutputStandard:
        def __init__(self, *, params, weights, comm) -> None:
            pass

        def fit(self, snapshots):
            self.n_blocks = 3  # 200 snapshots, blocks of 100 sharing 50 snapshots
            self.freq = np.arange(5.0)
            self.eigs = eigenvalues.copy()
            return self

        def get_modes_at_freq(self, frequency_index: int) -> np.ndarray:
            modes = np.ones((16, 3), dtype=complex)
            if frequency_index == 4:
                modes[:, 1] = np.nan
            return modes

    monkeypatch.setattr(spod_module, "Standard", ChosenOutputStandard)
    result = compute_spod(make_spod_case().data, block_size=100, modes=3)

    expected = np.array(
        [
            [False, False, True],
            [False, False, True],
            [False, False, False],
            [False, True, True],
            [False, True, False],
        ]
    )
    assert np.array_equal(np.isnan(result.modes).all(axis=1), expected)
    assert np.array_equal(np.isfinite(result.modes).all(axis=1), ~expected)
    assert np.array_equal(result.eigenvalues, eigenvalues)


def test_spod_rejects_more_modes_than_degrees_of_freedom() -> None:
    # 200 snapshots in blocks of 100 give 3 blocks, but there are only 2 degrees of freedom.
    data = SnapshotData(X=np.random.default_rng(0).standard_normal((2, 200)), t=np.arange(200) * 0.01)

    with pytest.raises(
        ValueError, match=r"between 1 and 2, the smaller of the number of blocks \(3\) and degrees of freedom \(2\)"
    ):
        compute_spod(data, block_size=100, modes=3)


def test_spod_stops_if_pyspod_uses_a_different_number_of_blocks(monkeypatch) -> None:
    # PySPOD uses 7 blocks of 50 snapshots for the 200 manufactured snapshots.
    monkeypatch.setattr(spod_module, "_compute_n_blocks", lambda n_snapshots, block_size, overlap: 2)

    with pytest.raises(RuntimeError, match="block-count calculations disagree"):
        compute_spod(make_spod_case().data, block_size=50)


def test_spod_passes_time_first_data_and_explicit_settings_to_pyspod(
    monkeypatch,
) -> None:
    """Check the FluidModes-to-PySPOD boundary without re-testing PySPOD."""
    captured: dict[str, object] = {}

    class RecordingStandard:
        def __init__(self, *, params, weights, comm) -> None:
            captured["params"] = params
            captured["weights"] = weights
            captured["comm"] = comm

        def fit(self, snapshots):
            captured["snapshots"] = snapshots
            self.n_blocks = 2  # 200 snapshots, blocks of 100 sharing 25 snapshots
            self.freq = np.array([0.0])
            self.eigs = np.array([[1.0]])
            return self

        def get_modes_at_freq(self, frequency_index: int) -> np.ndarray:
            assert frequency_index == 0
            return np.ones((16, 1), dtype=complex)

    monkeypatch.setattr(spod_module, "Standard", RecordingStandard)
    result = compute_spod(make_spod_case().data, block_size=100, overlap=0.25)

    params = captured["params"]
    assert isinstance(params, dict)
    assert params["n_dft"] == 100
    assert params["overlap"] == 25.0
    assert params["mean_type"] == "longtime"
    assert params["fullspectrum"] is False
    assert params["normalize_weights"] is False
    assert params["normalize_data"] is False
    assert params["n_modes_save"] == 1
    assert captured["weights"] is None
    assert captured["comm"] is None
    assert captured["snapshots"][0].shape == (200, 16, 1)
    assert result.modes.shape == (1, 16, 1)


def test_spod_plots_are_created_and_select_the_nearest_frequency(tmp_path) -> None:
    result = compute_spod(make_spod_case().data, block_size=100)
    spectrum = tmp_path / "spectrum.png"
    mode = tmp_path / "mode.png"

    plot_eigenvalue_spectrum(result, spectrum)
    selected_frequency = plot_spatial_mode(result, 5.4, 1, mode)

    assert spectrum.is_file()
    assert mode.is_file()
    assert selected_frequency == 5.0
