"""Compute SPOD of the jet directly with NumPy, without FluidModes."""

import numpy as np

from prepare_data import HERE, load_snapshots

REFERENCE = HERE / "reference"
BLOCK_SIZE = 256
OVERLAP = 128
N_MODES = 2  # modes saved at each frequency


def main() -> None:
    snapshots, time_step = load_snapshots()
    REFERENCE.mkdir(exist_ok=True)

    # Welch's method: the fluctuations about the temporal mean are split into overlapping blocks,
    # and the Fourier transform of each block, tapered with a Hamming window w, is one realization.
    # The transform is normalized as in PySPOD, which FluidModes uses: FFT(w q) / sum(w).
    fluctuations = snapshots - snapshots.mean(axis=0)
    window = np.hamming(BLOCK_SIZE)
    starts = range(0, len(fluctuations) - BLOCK_SIZE + 1, BLOCK_SIZE - OVERLAP)
    realizations = np.stack(
        [np.fft.rfft(window[:, None] * fluctuations[start:start + BLOCK_SIZE], axis=0) for start in starts],
        axis=2,
    ) / np.sum(window)  # [frequency, point, block]
    n_blocks = realizations.shape[2]

    # Method of snapshots at each frequency: the eigenvalues of the block correlation Q* Q / n
    # are the SPOD eigenvalues, and the modes are Q v / sqrt(n lambda).
    eigenvalues = np.empty((realizations.shape[0], n_blocks))
    modes = np.empty((realizations.shape[0], realizations.shape[1], N_MODES), dtype=complex)
    for index, q in enumerate(realizations):
        values, vectors = np.linalg.eigh(q.conj().T @ q / n_blocks)
        values, vectors = values[::-1], vectors[:, ::-1]  # largest first
        eigenvalues[index] = values
        modes[index] = q @ vectors[:, :N_MODES] / np.sqrt(n_blocks * values[:N_MODES])
    # The one-sided spectrum of real data holds the energy of the negative frequencies too.
    eigenvalues[1:-1] *= 2

    frequencies = np.fft.rfftfreq(BLOCK_SIZE, time_step)
    np.savez(REFERENCE / "spod.npz", frequencies=frequencies, eigenvalues=eigenvalues, modes=modes)
    print(f"Wrote {REFERENCE / 'spod.npz'}")


if __name__ == "__main__":
    main()
