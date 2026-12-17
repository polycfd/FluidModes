"""Write the jet pressure snapshots to data/jet.csv, the input of FluidModes."""

from pathlib import Path

import h5py
import numpy as np

HERE = Path(__file__).resolve().parent
MAT_PATH = HERE / "data" / "jetLES.mat"
CSV_PATH = HERE / "data" / "jet.csv"


def load_snapshots() -> tuple[np.ndarray, float]:
    """Return the pressure snapshots, one row per time, and the time step.

    Each field is written row by row. jetLES.mat is a MATLAB v7.3 (HDF5) file, which stores the MATLAB array p[time, r, x] with its
    dimensions reversed. Each field has 39 radial rows and 175 axial columns. The rows are
    reversed so that r increases upwards in the plots, with the jet axis at the bottom. This is
    the order that ``fluidmodes --grid-shape 39 175`` expects.
    """
    with h5py.File(MAT_PATH, "r") as contents:
        fields = np.asarray(contents["p"], dtype=float).transpose(2, 1, 0)
        time_step = float(contents["dt"][0, 0])
    return np.flip(fields, axis=1).reshape(fields.shape[0], -1), time_step


def main() -> None:
    snapshots, time_step = load_snapshots()
    time = time_step * np.arange(snapshots.shape[0])
    header = ",".join(["time", *(f"q{index}" for index in range(1, snapshots.shape[1] + 1))])
    # 17 significant digits store every value exactly.
    np.savetxt(CSV_PATH, np.column_stack((time, snapshots)), delimiter=",", header=header, comments="", fmt="%.17g")
    print(f"Wrote {snapshots.shape[0]} snapshots of {snapshots.shape[1]} points to {CSV_PATH}")


if __name__ == "__main__":
    main()
