"""Compare the FluidModes results in results/ with the independent reference in reference/."""

import numpy as np

from prepare_data import HERE

RESULTS = HERE / "results"
REFERENCE = HERE / "reference"


def mismatch(modes: np.ndarray, reference_modes: np.ndarray) -> np.ndarray:
    """Return 1 - |a* b| / (|a| |b|) for each pair of modes a, b, stored along axis 1.

    The value is 0 when two modes agree up to their complex phase, which is arbitrary.
    """
    correlation = np.abs(np.sum(modes.conj() * reference_modes, axis=1)) / (
        np.linalg.norm(modes, axis=1) * np.linalg.norm(reference_modes, axis=1)
    )
    return 1 - correlation


def main() -> None:
    reference = np.load(REFERENCE / "spod.npz")
    frequencies = np.loadtxt(RESULTS / "spod" / "eigenvalues.csv", delimiter=",", skiprows=1)[:, 0]
    eigenvalues = np.load(RESULTS / "spod" / "eigenvalues.npy")
    modes = np.load(RESULTS / "spod" / "modes.npy")
    leading = reference["eigenvalues"][:, :1]
    print("SPOD")
    print(f"  frequencies, largest difference: {np.max(np.abs(frequencies - reference['frequencies'])):.1e}")
    print(f"  eigenvalues, largest difference relative to the leading eigenvalue at the same frequency: "
          f"{np.max(np.abs(eigenvalues - reference['eigenvalues']) / leading):.1e}")
    print(f"  modes 1 and 2 at all {len(frequencies)} frequencies, largest 1 - correlation: "
          f"{np.max(mismatch(modes, reference['modes'])):.1e}")


if __name__ == "__main__":
    main()
