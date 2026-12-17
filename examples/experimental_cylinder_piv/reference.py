"""Compute POD and exact DMD of the PIV snapshots directly with NumPy, without FluidModes."""

import numpy as np

from prepare_data import HERE, TIME_STEP, load_snapshots

REFERENCE = HERE / "reference"
N_POD_MODES = 10  # leading POD modes saved for the comparison
DMD_RANK = 12


def main() -> None:
    snapshots = load_snapshots()
    REFERENCE.mkdir(exist_ok=True)

    # POD of the fluctuations about the temporal mean: X - mean = U S V^T.
    modes, singular_values, _ = np.linalg.svd(snapshots - snapshots.mean(axis=1, keepdims=True), full_matrices=False)
    energy_fractions = singular_values**2 / np.sum(singular_values**2)
    np.savez(REFERENCE / "pod.npz", singular_values=singular_values, energy_fractions=energy_fractions, modes=modes[:, :N_POD_MODES])

    # Exact DMD of rank r (Tu et al. 2014) of the snapshots X1 = X[:, :-1] and X2 = X[:, 1:]:
    # X1 = U S V*, truncated to r, A = U* X2 V S^-1, A W = W L, modes X2 V S^-1 W.
    x1, x2 = snapshots[:, :-1], snapshots[:, 1:]
    u, s, vh = np.linalg.svd(x1, full_matrices=False)
    u, s, v = u[:, :DMD_RANK], s[:DMD_RANK], vh[:DMD_RANK].conj().T
    eigenvalues, w = np.linalg.eig(u.conj().T @ x2 @ v / s)
    rates = np.log(eigenvalues) / TIME_STEP
    np.savez(
        REFERENCE / "dmd.npz",
        eigenvalues=eigenvalues,
        growth_rates=rates.real,
        frequencies=rates.imag / (2 * np.pi),
        modes=x2 @ v / s @ w,
    )
    print(f"Wrote {REFERENCE / 'pod.npz'} and {REFERENCE / 'dmd.npz'}")


if __name__ == "__main__":
    main()
