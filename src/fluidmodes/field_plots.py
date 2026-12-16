"""Drawing of spatial modes on their image grid."""

from __future__ import annotations

import numpy as np
from matplotlib.axes import Axes
from matplotlib.figure import Figure


def draw_mode_image(figure: Figure, axis: Axes, values: np.ndarray, spatial_shape: tuple[int, ...]) -> None:
    """Draw real mode values as an image in the orientation of the input frames.

    Row 0 is at the top and pixels are square. A diverging colour map shows positive values in
    red and negative values in blue, with limits symmetric about zero, so that both signs, which
    are arbitrary for a mode, are drawn alike.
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
    figure.colorbar(image, ax=axis, label="Mode amplitude")
    axis.set_xlabel("x index")
    axis.set_ylabel("y index")
