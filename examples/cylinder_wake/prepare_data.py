"""Write the cylinder-wake vorticity snapshots to data/cylinder.csv, the input of FluidModes."""

from pathlib import Path

import numpy as np
from scipy.io import loadmat

HERE = Path(__file__).resolve().parent
MAT_PATH = HERE / "data" / "CYLINDER_ALL.mat"
CSV_PATH = HERE / "data" / "cylinder.csv"
N_Y, N_X = 199, 449  # cross-stream and streamwise grid points
TIME_STEP = 0.2  # simulation time step 0.02, every 10th step saved


def load_snapshots() -> np.ndarray:
    """Return the vorticity snapshots, one column per time, each field written row by row.

    VORTALL stores each field column by column (MATLAB order). Here each field is written row
    by row, with the rows reversed so that the cross-stream index increases upwards in the
    plots. This is the order that ``fluidmodes --grid-shape 199 449`` expects.
    """
    fields = loadmat(MAT_PATH)["VORTALL"].reshape(N_Y, N_X, -1, order="F")
    return np.flip(fields, axis=0).reshape(N_Y * N_X, -1)


def main() -> None:
    snapshots = load_snapshots()
    time = TIME_STEP * np.arange(snapshots.shape[1])
    header = ",".join(["time", *(f"q{index}" for index in range(1, snapshots.shape[0] + 1))])
    # 17 significant digits store every value exactly.
    np.savetxt(CSV_PATH, np.column_stack((time, snapshots.T)), delimiter=",", header=header, comments="", fmt="%.17g")
    print(f"Wrote {snapshots.shape[1]} snapshots of {snapshots.shape[0]} points to {CSV_PATH}")


if __name__ == "__main__":
    main()
