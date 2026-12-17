# Cylinder wake: POD and DMD

This example applies POD and DMD to the vorticity of the two-dimensional flow
past a circular cylinder at `Re = 100`, the dataset of J. N. Kutz, S. L.
Brunton, B. W. Brunton, and J. L. Proctor, *Dynamic Mode Decomposition:
Data-Driven Modeling of Complex Systems*, SIAM, 2016
([DOI 10.1137/1.9781611974508](https://doi.org/10.1137/1.9781611974508)). The results of
FluidModes are checked against an independent calculation with NumPy.

## Data

Download http://dmdbook.com/DATA.zip and place `DATA/FLUIDS/CYLINDER_ALL.mat`
in the `data/` folder of this example. Its `VORTALL` array holds 151 vorticity
snapshots of `199 x 449` grid points (cross-stream by streamwise). The flow was
simulated with a time step of `0.02`, and every 10th step was saved, so the
snapshots are `0.2` apart.

## Run

From this folder:

```bash
python prepare_data.py
fluidmodes pod data/cylinder.csv --digits 17 --grid-shape 199 449 --plot-modes 1 2 --output results/pod --figures results/figures
fluidmodes dmd data/cylinder.csv --rank 21 --digits 17 --grid-shape 199 449 --plot-modes 10 --output results/dmd --figures results/figures
python reference.py
python compare.py
```

- `prepare_data.py` writes the snapshots to `data/cylinder.csv`, one snapshot
  per row and each field row by row, as `--grid-shape 199 449` expects.
- POD analyzes the fluctuations about the temporal mean, the default of
  `fluidmodes pod`. DMD analyzes the snapshots as they are, at rank 21.
- `--digits 17` writes the CSV results with all their digits, for the
  comparison.
- DMD mode 10 is the vortex-shedding mode, the mode with the frequency
  `0.165396` in `results/dmd/eigenvalues.csv`. FluidModes numbers the DMD
  modes in the order in which the eigenvalue solver returns them, so on another
  system this mode may have another number.
- `reference.py` computes POD and exact DMD directly with NumPy, without
  FluidModes, and `compare.py` prints the differences between the two.

## Validation

`compare.py` prints:

```text
POD
  singular values, largest difference relative to the first: 7.0e-16
  energy fractions, largest difference: 2.8e-16
  modes 1 to 10, largest 1 - correlation: 3.3e-16
DMD
  eigenvalues, largest difference: 1.5e-15
  growth rates, largest difference: 7.0e-15
  frequencies, largest difference: 4.4e-16
  modes 1 to 21, largest 1 - correlation: 2.6e-15
```

FluidModes and the reference agree to round-off; the last digits of these
values can change from run to run. The correlation of two modes allows for the
arbitrary sign of a POD mode and the arbitrary complex phase of a DMD mode.

## Results

![POD energy spectrum](figures/pod_energy.png)

The POD energy fractions come in pairs of nearly equal energy. The vortex
street is a travelling pattern, and two modes, shifted by about a quarter
wavelength, are needed to represent it. Modes 1 and 2 hold 81.5 % of the fluctuation energy.

![POD mode 1](figures/pod_mode_1.png)
![POD mode 2](figures/pod_mode_2.png)

The sign of a POD mode is arbitrary: a mode multiplied by `-1` describes the
same flow.

![DMD eigenvalues](figures/dmd_eigenvalues.png)

The DMD eigenvalues lie on the unit circle: the wake oscillates periodically,
without growing or decaying. Their frequencies are multiples of the shedding
frequency `f = 0.165396`, close to the expected Strouhal number `St ≈ 0.16`.

![DMD mode 10, the shedding mode](figures/dmd_mode_10.png)

The real and imaginary parts of the shedding mode are two snapshots of the
travelling pattern of the vorticity fluctuations, a quarter period apart.

## References

- J. N. Kutz, S. L. Brunton, B. W. Brunton, and J. L. Proctor, *Dynamic Mode
  Decomposition: Data-Driven Modeling of Complex Systems*, SIAM, 2016,
  [DOI 10.1137/1.9781611974508](https://doi.org/10.1137/1.9781611974508).
- J. H. Tu, C. W. Rowley, D. M. Luchtenburg, S. L. Brunton, and J. N. Kutz,
  “On dynamic mode decomposition: Theory and applications,” *Journal of
  Computational Dynamics* 1(2), 391–421, 2014,
  [DOI 10.3934/jcd.2014.1.391](https://doi.org/10.3934/jcd.2014.1.391).
