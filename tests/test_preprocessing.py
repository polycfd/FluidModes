import numpy as np
import pytest

from fluidmodes.dmd import compute_dmd
from fluidmodes.pod import compute_pod
from fluidmodes.preprocessing import subtract_temporal_mean
from fluidmodes.snapshots import SnapshotData
from fluidmodes.spod import compute_spod

ANALYSES = {
    "POD": lambda data, subtract_mean: compute_pod(data, subtract_mean=subtract_mean),
    "DMD": lambda data, subtract_mean: compute_dmd(data, subtract_mean=subtract_mean),
    "SPOD": lambda data, subtract_mean: compute_spod(data, block_size=100, subtract_mean=subtract_mean),
}
TIME = np.arange(1001) * 0.01


def test_temporal_mean_subtraction_preserves_metadata_and_input() -> None:
    original = SnapshotData(
        X=np.array([[1.0, 3.0, 5.0], [2.0, 4.0, 8.0]]),
        t=np.array([0.0, 0.2, 0.4]),
        labels=("q1", "q2"),
        time_label="time",
        spatial_shape=(1, 2),
    )
    original_values = original.X.copy()

    result = subtract_temporal_mean(original)

    assert np.allclose(result.mean, [3.0, 14.0 / 3.0])
    assert np.allclose(np.mean(result.data.X, axis=1), 0.0)
    assert np.array_equal(result.data.t, original.t)
    assert result.data.labels == original.labels
    assert result.data.time_label == original.time_label
    assert result.data.spatial_shape == original.spatial_shape
    assert np.array_equal(original.X, original_values)


@pytest.mark.parametrize("analysis_name", ANALYSES)
@pytest.mark.parametrize("value", [1.0, 0.1])
def test_analyses_reject_constant_data(analysis_name: str, value: float) -> None:
    data = SnapshotData(X=np.full((3, TIME.size), value), t=TIME)
    # The mean of 0.1 repeated 1001 times is inexact, so mean subtraction leaves round-off fluctuations.
    assert np.any(subtract_temporal_mean(data).data.X) == (value == 0.1)

    with pytest.raises(ValueError, match=f"{analysis_name} requires data that vary in time"):
        ANALYSES[analysis_name](data, True)


@pytest.mark.parametrize("analysis_name", ANALYSES)
def test_analyses_reject_all_zero_data_without_mean_subtraction(analysis_name: str) -> None:
    data = SnapshotData(X=np.zeros((3, TIME.size)), t=TIME)

    with pytest.raises(ValueError, match=f"{analysis_name} requires data that are not all zero"):
        ANALYSES[analysis_name](data, False)


def test_analyses_accept_data_in_which_only_some_degrees_of_freedom_vary() -> None:
    oscillation = 2.0 * np.pi * 3.0 * TIME
    data = SnapshotData(X=np.vstack([np.full(TIME.size, 0.1), np.sin(oscillation), np.cos(oscillation)]), t=TIME)

    compute_pod(data)
    # DMD's default, without mean subtraction: subtracting the mean would turn the constant row into
    # zeros or round-off values, which PyDMD rightly reports as ill-conditioned data.
    compute_dmd(data)
    compute_spod(data, block_size=100)
