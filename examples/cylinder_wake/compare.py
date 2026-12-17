"""Compare the FluidModes results in results/ with the independent reference in reference/."""

import numpy as np

from prepare_data import HERE

RESULTS = HERE / "results"
REFERENCE = HERE / "reference"


def table(path) -> np.ndarray:
    """Return the values of a FluidModes CSV table without its header."""
    return np.loadtxt(path, delimiter=",", skiprows=1)


def mismatch(modes: np.ndarray, reference_modes: np.ndarray) -> np.ndarray:
    """Return 1 - |a* b| / (|a| |b|) for each pair of columns a, b.

    The value is 0 when two modes agree up to their sign or complex phase, which is arbitrary.
    """
    correlation = np.abs(np.sum(modes.conj() * reference_modes, axis=0)) / (
        np.linalg.norm(modes, axis=0) * np.linalg.norm(reference_modes, axis=0)
    )
    return 1 - correlation


def main() -> None:
    pod = np.load(REFERENCE / "pod.npz")
    singular_values = table(RESULTS / "pod" / "singular_values.csv")[:, 1]
    energy_fractions = table(RESULTS / "pod" / "energy.csv")[:, 1]
    n_modes = pod["modes"].shape[1]
    modes = np.load(RESULTS / "pod" / "modes.npy")[:, :n_modes]
    print("POD")
    print(f"  singular values, largest difference relative to the first: "
          f"{np.max(np.abs(singular_values - pod['singular_values'])) / pod['singular_values'][0]:.1e}")
    print(f"  energy fractions, largest difference: {np.max(np.abs(energy_fractions - pod['energy_fractions'])):.1e}")
    print(f"  modes 1 to {n_modes}, largest 1 - correlation: {np.max(mismatch(modes, pod['modes'])):.1e}")

    dmd = np.load(REFERENCE / "dmd.npz")
    eigenvalues = np.load(RESULTS / "dmd" / "eigenvalues.npy")
    # The two calculations may list the eigenvalues in different orders, so each reference
    # eigenvalue is paired with the nearest FluidModes eigenvalue.
    order = np.argmin(np.abs(dmd["eigenvalues"][:, None] - eigenvalues[None, :]), axis=1)
    if not np.array_equal(np.sort(order), np.arange(eigenvalues.size)):
        raise ValueError("The DMD eigenvalues cannot be paired one to one.")
    eigenvalue_table = table(RESULTS / "dmd" / "eigenvalues.csv")[order]
    modes = np.load(RESULTS / "dmd" / "modes.npy")[:, order]
    print("DMD")
    print(f"  eigenvalues, largest difference: {np.max(np.abs(eigenvalues[order] - dmd['eigenvalues'])):.1e}")
    print(f"  growth rates, largest difference: {np.max(np.abs(eigenvalue_table[:, 3] - dmd['growth_rates'])):.1e}")
    print(f"  frequencies, largest difference: {np.max(np.abs(eigenvalue_table[:, 4] - dmd['frequencies'])):.1e}")
    print(f"  modes 1 to {eigenvalues.size}, largest 1 - correlation: {np.max(mismatch(modes, dmd['modes'])):.1e}")


if __name__ == "__main__":
    main()
