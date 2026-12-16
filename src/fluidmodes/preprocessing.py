"""Preprocessing operations for FluidModes snapshot data."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from fluidmodes.snapshots import SnapshotData


@dataclass(frozen=True)
class MeanSubtractionResult:
    """Fluctuation snapshots and the time-mean field removed from them."""

    data: SnapshotData
    mean: NDArray[np.float64]


def require_variation(data: SnapshotData, *, subtract_mean: bool, analysis_name: str) -> None:
    """Reject data that leave nothing to analyze.

    With mean subtraction, at least one degree of freedom must vary in time; without it, at
    least one value must be non-zero. The input itself is checked: the temporal mean of
    identical values is not always exact in floating point (for example, 0.1 repeated 1001
    times), so constant data can leave round-off fluctuations after mean subtraction.
    """
    if subtract_mean and np.all(np.ptp(data.X, axis=1) == 0.0):
        raise ValueError(
            f"{analysis_name} requires data that vary in time, but every degree of freedom is "
            "constant, so there are no fluctuations about the temporal mean."
        )
    if not subtract_mean and not np.any(data.X):
        raise ValueError(f"{analysis_name} requires data that are not all zero.")


def subtract_temporal_mean(data: SnapshotData) -> MeanSubtractionResult:
    """Return fluctuations about the per-DOF temporal mean.

    For each degree of freedom, this forms
    ``X'[i, k] = X[i, k] - (1 / n_time) sum_l X[i, l]``. The returned mean
    permits interpretation of the base field and reconstruction of the
    corresponding original-field approximation.
    """
    mean = np.mean(data.X, axis=1)
    centered = SnapshotData(
        X=data.X - mean[:, None],
        t=data.t.copy(),
        labels=data.labels,
        time_label=data.time_label,
        spatial_shape=data.spatial_shape,
    )
    return MeanSubtractionResult(data=centered, mean=mean)
