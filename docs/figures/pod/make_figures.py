"""Draw the cylinder-wake snapshot, mean, and fluctuation of docs/3_pod.md into this folder.

Needs examples/cylinder_wake/data/cylinder.csv, which the example's prepare_data.py writes.
Run from anywhere: python docs/figures/pod/make_figures.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent
CSV_PATH = HERE.parents[2] / "examples" / "cylinder_wake" / "data" / "cylinder.csv"
N_Y, N_X = 199, 449  # the --grid-shape of the example


def main() -> None:
    snapshots = np.loadtxt(CSV_PATH, delimiter=",", skiprows=1)[:, 1:]  # one row per snapshot
    snapshot = snapshots[0].reshape(N_Y, N_X)
    mean = snapshots.mean(axis=0).reshape(N_Y, N_X)
    fluctuation = snapshot - mean
    # Near the cylinder, the vorticity of the snapshot and the mean reaches about 18; a colour
    # scale clipped at 4 shows the wake, where nearly all values lie.
    panels = (
        (snapshot, "Snapshot at t = 0", 4.0, "Vorticity (clipped at ±4)"),
        (mean, f"Mean of all {snapshots.shape[0]} snapshots", 4.0, "Vorticity (clipped at ±4)"),
        (fluctuation, "Fluctuation: snapshot minus mean", np.abs(fluctuation).max(), "Vorticity"),
    )
    figure, axes = plt.subplots(3, 1, figsize=(7.0, 8.4), layout="constrained")
    for axis, (field, title, limit, label) in zip(axes, panels):
        image = axis.imshow(field, cmap="RdBu_r", vmin=-limit, vmax=limit)
        axis.set(title=title, xlabel="x index", ylabel="y index")
        figure.colorbar(image, ax=axis, label=label)
    figure.savefig(HERE / "cylinder_snapshot_mean_fluctuation.png", dpi=150)
    plt.close(figure)


if __name__ == "__main__":
    main()
