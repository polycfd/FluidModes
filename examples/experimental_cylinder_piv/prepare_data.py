"""Write the cylinder-wake PIV snapshots to data/piv.csv, the input of FluidModes."""

from pathlib import Path

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
MAT_PATH = HERE / "data" / "cylinder_vel.mat"
CSV_PATH = HERE / "data" / "piv.csv"
N_SNAPSHOTS = 2000  # the first 2000 of the 8000 snapshots; Tu et al. (2014) also analyze 2000
TIME_STEP = 0.05  # seconds: the PIV data were acquired at 20 Hz


def load_snapshots() -> np.ndarray:
    """Return the velocity snapshots, one column per time.

    The arrays u and v have the shape (135, 80, 8000), with time last. Each snapshot holds the
    135 x 80 values of u, written row by row, followed by those of v.
    """
    contents = loadmat(MAT_PATH, variable_names=("u", "v"))
    return np.vstack([contents[name][:, :, :N_SNAPSHOTS].reshape(-1, N_SNAPSHOTS) for name in ("u", "v")])


def main() -> None:
    snapshots = load_snapshots()
    time = TIME_STEP * np.arange(snapshots.shape[1])
    header = ",".join(["time", *(f"q{index}" for index in range(1, snapshots.shape[0] + 1))])
    # 17 significant digits store every value exactly.
    np.savetxt(CSV_PATH, np.column_stack((time, snapshots.T)), delimiter=",", header=header, comments="", fmt="%.17g")
    print(f"Wrote {snapshots.shape[1]} snapshots of {snapshots.shape[0]} values to {CSV_PATH}")


if __name__ == "__main__":
    main()
