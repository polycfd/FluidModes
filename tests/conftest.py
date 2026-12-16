import matplotlib.pyplot as plt
import pytest
from matplotlib.figure import Figure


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
