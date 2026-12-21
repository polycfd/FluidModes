import numpy as np
import pytest

from fluidmodes.snapshots import SnapshotData, uniform_time_step


def test_snapshot_data_accepts_valid_matrix() -> None:
    data = SnapshotData(
        X=[[1, 2, 3], [4, 5, 6]],
        t=[0.0, 0.1, 0.2],
        labels=("a", "b"),
        spatial_shape=(1, 2),
    )

    assert data.X.shape == (2, 3)
    assert np.array_equal(data.t, [0.0, 0.1, 0.2])
    assert data.labels == ("a", "b")
    assert data.spatial_shape == (1, 2)


@pytest.mark.parametrize(
    ("X", "t", "message"),
    [
        ([1, 2, 3], [0.0, 0.1, 0.2], "two-dimensional"),
        ([[1, 2], [3, 4]], [0.0], "Number of time coordinates"),
        ([[1, 2], [3, 4]], [0.0, 0.0], "strictly increasing"),
        ([[1, np.nan], [3, 4]], [0.0, 0.1], "finite"),
    ],
)
def test_snapshot_data_rejects_invalid_data(X: object, t: object, message: str) -> None:
    with pytest.raises(ValueError, match=message):
        SnapshotData(X=X, t=t)


def test_snapshot_data_rejects_decreasing_unsigned_integer_times() -> None:
    # Differences of unsigned integers wrap around: 1 - 2 is 4294967295 for uint32.
    with pytest.raises(ValueError, match="strictly increasing"):
        SnapshotData(X=[[1, 2, 3]], t=np.array([2, 1, 0], dtype=np.uint32))


def test_snapshot_data_rejects_incompatible_spatial_shape() -> None:
    with pytest.raises(ValueError, match="Product of spatial shape"):
        SnapshotData(X=[[1, 2], [3, 4]], t=[0.0, 0.1], spatial_shape=(3, 1))


def test_uniform_time_step_accepts_rounded_time_values_and_uses_the_mean_spacing() -> None:
    # Time step 1/3 written with four decimals: consecutive differences are 0.3333 or 0.3334.
    time = np.round(np.arange(30) / 3.0, 4)

    time_step = uniform_time_step(time, analysis_name="DMD")

    assert time_step == (time[-1] - time[0]) / 29
    assert abs(time_step - 1.0 / 3.0) < 1e-5


def test_uniform_time_step_keeps_an_exactly_given_time_step() -> None:
    # PNG frames get the times k * dt. Their mean spacing, (79 * 0.03) / 79, can differ from 0.03 in
    # the last digit, so the exact spacing is returned instead.
    time = np.arange(80) * 0.03

    assert uniform_time_step(time, analysis_name="DMD") == 0.03


@pytest.mark.parametrize(("shift", "accepted"), [(0.009, True), (0.011, False)])
def test_uniform_time_step_accepts_deviations_up_to_one_hundredth_of_a_step(
    shift: float, accepted: bool
) -> None:
    # Moving an interior time value leaves the mean spacing at exactly 0.1.
    time = np.arange(11) * 0.1
    time[5] += shift * 0.1

    if accepted:
        assert uniform_time_step(time, analysis_name="SPOD") == pytest.approx(0.1, rel=1e-12)
    else:
        with pytest.raises(ValueError, match="uniformly sampled"):
            uniform_time_step(time, analysis_name="SPOD")


def test_uniform_time_step_rejects_a_missing_snapshot() -> None:
    time = np.delete(np.arange(10) * 0.1, 4)

    with pytest.raises(ValueError, match="uniformly sampled"):
        uniform_time_step(time, analysis_name="SPOD")
