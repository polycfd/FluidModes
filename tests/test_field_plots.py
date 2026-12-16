import matplotlib.pyplot as plt
import numpy as np
import pytest
from matplotlib.figure import Figure

from fluidmodes.dmd import DMDResult
from fluidmodes.dmd_plots import plot_spatial_mode as plot_dmd_mode
from fluidmodes.pod import PODResult
from fluidmodes.pod_plots import plot_spatial_mode as plot_pod_mode
from fluidmodes.spod import SPODResult
from fluidmodes.spod_plots import plot_spatial_mode as plot_spod_mode

# A 20 x 80 frame whose values grow from the first row to the last, so that a vertical flip
# would show; the largest magnitude is 800.
SHAPE = (20, 80)
VALUES = np.arange(1600.0) - 800.0


@pytest.fixture
def figures(monkeypatch):
    """Collect the figures that the plotting functions close after saving, and close them later."""
    collected: list[Figure] = []
    close = plt.close

    def keep_figure_open(figure=None) -> None:
        if isinstance(figure, Figure):
            collected.append(figure)
        else:
            close(figure)  # for example close("all"), which pyplot calls when it selects its backend

    monkeypatch.setattr(plt, "close", keep_figure_open)
    yield collected
    for figure in collected:
        close(figure)


def drawn_images(figure) -> list:
    figure.canvas.draw()
    return [image for axis in figure.axes for image in axis.get_images()]


def check_image(image, values: np.ndarray, limit: float) -> None:
    assert image.origin == "upper"
    assert np.array_equal(image.get_array(), values.reshape(SHAPE))
    assert image.get_cmap().name == "RdBu_r"
    assert image.get_clim() == (-limit, limit)
    # Square pixels: the plot box has the proportions of the 20 x 80 frame.
    box = image.axes.get_window_extent()
    assert box.height / box.width == pytest.approx(SHAPE[0] / SHAPE[1], rel=1e-9)


def test_pod_mode_image_keeps_orientation_and_shape_and_centres_colours_on_zero(tmp_path, figures) -> None:
    result = PODResult(
        modes=VALUES[:, None],
        singular_values=np.array([1.0]),
        energy_fractions=np.array([1.0]),
        coefficients=np.ones((1, 2)),
        rank=1,
        mean=None,
        time=np.array([0.0, 1.0]),
        spatial_shape=SHAPE,
    )

    plot_pod_mode(result, 1, tmp_path / "mode_1.png")

    (image,) = drawn_images(figures[0])
    check_image(image, VALUES, 800.0)


def test_dmd_mode_images_scale_each_part_and_show_a_zero_part_in_the_centre_colour(tmp_path, figures) -> None:
    modes = np.column_stack((VALUES + 0.5j * VALUES, VALUES + 0.0j))
    result = DMDResult(
        eigenvalues=np.array([1.0 + 0.0j, 0.5 + 0.0j]),
        continuous_eigenvalues=np.zeros(2, dtype=complex),
        growth_rates=np.zeros(2),
        frequencies=np.zeros(2),
        modes=modes,
        amplitudes=np.ones(2, dtype=complex),
        dynamics=np.ones((2, 2), dtype=complex),
        rank=2,
        time=np.array([0.0, 1.0]),
        time_step=1.0,
        mean=None,
        spatial_shape=SHAPE,
    )

    plot_dmd_mode(result, 1, tmp_path / "mode_1.png")
    plot_dmd_mode(result, 2, tmp_path / "mode_2.png")

    real_part, imaginary_part = drawn_images(figures[0])
    check_image(real_part, VALUES, 800.0)
    check_image(imaginary_part, 0.5 * VALUES, 400.0)
    # Mode 2 has an imaginary part that is zero everywhere: limits of +-1 draw it in the centre colour.
    _, zero_part = drawn_images(figures[1])
    check_image(zero_part, np.zeros(VALUES.size), 1.0)


def test_spod_mode_image_keeps_orientation_and_shape_and_centres_colours_on_zero(tmp_path, figures) -> None:
    result = SPODResult(
        frequencies=np.array([0.0, 1.0]),
        eigenvalues=np.ones((2, 2)),
        modes=np.stack((VALUES + 0.0j, -2.0j * VALUES))[:, :, None],
        block_size=4,
        overlap=0.5,
        n_blocks=2,
        time_step=1.0,
        mean=None,
        spatial_shape=SHAPE,
    )

    plot_spod_mode(result, 1.0, 1, tmp_path / "mode_1_frequency_1.png")

    real_part, imaginary_part = drawn_images(figures[0])
    check_image(real_part, np.zeros(VALUES.size), 1.0)
    check_image(imaginary_part, -2.0 * VALUES, 1600.0)
