"""Drawing of spatial modes on their image grid."""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure
from mpl_toolkits.axes_grid1 import make_axes_locatable


def draw_mode_image(figure: Figure, axis: Axes, values: np.ndarray, spatial_shape: tuple[int, ...]) -> None:
    """Draw real mode values as an image in the orientation of the input frames.

    Row 0 is at the top and pixels are square. A diverging colour map shows positive values in
    red and negative values in blue, with limits symmetric about zero, so that both signs, which
    are arbitrary for a mode, are drawn alike. The colour bar has the height of the image.
    """
    limit = float(np.max(np.abs(values)))
    if limit == 0.0:
        # Limits of +-0 would draw zero in the most negative colour; +-1 draws it in the centre colour.
        limit = 1.0
    image = axis.imshow(
        values.reshape(spatial_shape),
        origin="upper",
        aspect="equal",
        cmap="RdBu_r",
        vmin=-limit,
        vmax=limit,
    )
    # A colour bar attached to the image axes takes the image's height, not the figure's.
    colour_bar_axis = make_axes_locatable(axis).append_axes("right", size="4%", pad=0.08)
    figure.colorbar(image, cax=colour_bar_axis, label="Mode amplitude")
    axis.set_xlabel("x index")
    axis.set_ylabel("y index")


def complex_mode_figure(spatial_shape: tuple[int, ...] | None) -> tuple[Figure, np.ndarray]:
    """Create a figure with one panel each for the real and imaginary part of a complex mode.

    Image fields wider than tall are stacked vertically, so that each part uses the full width,
    and the figure height follows the aspect ratio of the field, so that no empty band separates
    the parts. Other fields and line plots are placed side by side, spaced by matplotlib's tight
    layout. The figure is complete in its layout; callers draw and save it without adjusting it.
    """
    if spatial_shape is not None and len(spatial_shape) == 2 and spatial_shape[1] > spatial_shape[0]:
        n_y, n_x = spatial_shape
        # In inches: each image is about 4.7 wide with the default margins, and each panel has
        # room above the image for its title and below it for the x-axis labels.
        image_height = 4.7 * n_y / n_x
        title_room = label_room = 0.55
        height = 2 * (title_room + image_height + label_room)
        figure, axes = plt.subplots(2, 1, figsize=(6.4, height))
        figure.subplots_adjust(
            top=1 - title_room / height,
            bottom=label_room / height,
            hspace=(title_room + label_room) / image_height,
        )
        return figure, axes
    return plt.subplots(1, 2, figsize=(8, 3.5), layout="tight")
