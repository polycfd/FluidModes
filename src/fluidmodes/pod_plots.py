"""Plots of POD energy, spatial structures, and temporal coefficients."""

from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import MaxNLocator

from fluidmodes.field_plots import draw_mode_image
from fluidmodes.pod import PODResult


def plot_energy_spectrum(result: PODResult, path: str | Path) -> None:
    """Save modal energy fraction versus one-based POD mode number on a logarithmic axis."""
    figure, axis = plt.subplots()
    mode_numbers = np.arange(1, result.rank + 1)
    axis.semilogy(mode_numbers, result.energy_fractions, marker="o", markersize=3)
    # Singular values within numpy.linalg.matrix_rank's tolerance for the analyzed snapshot matrix
    # cannot be told apart from round-off (for example, the last mode after mean subtraction when
    # there are at least as many degrees of freedom as snapshots). They do not set the axis range,
    # which would otherwise span about 30 decades; their values remain in energy.csv.
    n_dof, n_time = result.modes.shape[0], result.time.size
    tolerance = max(n_dof, n_time) * np.finfo(float).eps * result.singular_values[0]
    resolved = result.energy_fractions[result.singular_values > tolerance]
    axis.set_ylim(0.5 * np.min(resolved), 2.0 * np.max(resolved))
    axis.set_xlabel("Mode number")
    axis.set_ylabel("Modal energy fraction")
    # Whole mode numbers only, including for a single mode, and no tick at the nonexistent mode 0.
    axis.set_xlim(0.5, result.rank + 0.5)
    axis.xaxis.set_major_locator(MaxNLocator(integer=True, min_n_ticks=1))
    axis.set_title("POD modal energy spectrum")
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def plot_spatial_mode(result: PODResult, mode_number: int, path: str | Path) -> None:
    """Save one spatial POD mode as an image or DOF-index line plot."""
    mode = _spatial_mode(result, mode_number)
    figure, axis = plt.subplots()
    if result.spatial_shape is not None and len(result.spatial_shape) == 2:
        draw_mode_image(figure, axis, mode, result.spatial_shape)
    else:
        axis.plot(np.arange(mode.size), mode)
        axis.set_xlabel("Degree-of-freedom index")
        axis.set_ylabel("Mode amplitude")
    axis.set_title(f"POD mode {mode_number}")
    figure.tight_layout()
    figure.savefig(path, dpi=150, bbox_inches="tight")
    plt.close(figure)


def plot_temporal_coefficient(result: PODResult, mode_number: int, path: str | Path) -> None:
    """Save the coefficient multiplying one spatial POD mode versus time."""
    coefficient = _temporal_coefficient(result, mode_number)
    figure, axis = plt.subplots()
    axis.plot(result.time, coefficient)
    axis.set_xlabel("Time")
    axis.set_ylabel("Temporal coefficient")
    axis.set_title(f"POD coefficient {mode_number}")
    figure.tight_layout()
    figure.savefig(path, dpi=150)
    plt.close(figure)


def _spatial_mode(result: PODResult, mode_number: int) -> np.ndarray:
    if not isinstance(mode_number, int) or not 1 <= mode_number <= result.rank:
        raise ValueError(f"Mode number must be between 1 and {result.rank}.")
    return result.modes[:, mode_number - 1]


def _temporal_coefficient(result: PODResult, mode_number: int) -> np.ndarray:
    if not isinstance(mode_number, int) or not 1 <= mode_number <= result.rank:
        raise ValueError(f"Mode number must be between 1 and {result.rank}.")
    return result.coefficients[mode_number - 1]
