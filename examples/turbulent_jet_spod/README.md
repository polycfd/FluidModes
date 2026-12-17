# Turbulent jet: SPOD

This example applies SPOD to the pressure of a Mach 0.9 turbulent jet, the
large-eddy simulation distributed with the original
[MATLAB SPOD code](https://github.com/SpectralPOD/spod_matlab). The results of
FluidModes are checked against an independent calculation with NumPy.

## Data

Download `jet_data/jetLES.mat` from the
[MATLAB SPOD repository](https://github.com/SpectralPOD/spod_matlab) and place
it in the `data/` folder of this example. Its license permits academic and
other non-commercial use, subject to its conditions. The file holds 5000
snapshots of the axisymmetric component (azimuthal wavenumber `m = 0`) of the
pressure on `39 x 175` grid points (radial by axial), `0.2` apart in time.

## Run

From this folder:

```bash
python prepare_data.py
fluidmodes spod data/jet.csv --block-size 256 --modes 2 --grid-shape 39 175 --plot-frequency 0.17578125 --plot-frequency 0.2734375 --plot-frequency 0.37109375 --output results/spod --figures results/figures
python reference.py
python compare.py
```

- `prepare_data.py` writes the snapshots to `data/jet.csv`, one snapshot per
  row and each field row by row, with the jet axis as the bottom row, as
  `--grid-shape 39 175` expects.
- SPOD subtracts the temporal mean and splits the snapshots into 38 blocks of
  256 snapshots, which overlap by half (the default), each tapered with a
  Hamming window. `--modes 2` saves the two leading modes at each frequency.
- The three plotted frequencies, `k / (256 x 0.2)` for `k = 9, 14, 19`, and the
  settings follow `example_2.m` of the MATLAB code.
- `reference.py` computes SPOD directly with NumPy, without FluidModes, and
  `compare.py` prints the differences between the two. The reference
  normalizes the Fourier transform of each block as PySPOD does, which
  FluidModes uses. The MATLAB code normalizes it differently, which scales all
  eigenvalues by one constant factor.

## Validation

`compare.py` prints:

```text
SPOD
  frequencies, largest difference: 0.0e+00
  eigenvalues, largest difference relative to the leading eigenvalue at the same frequency: 7.2e-15
  modes 1 and 2 at all 129 frequencies, largest 1 - correlation: 5.6e-15
```

FluidModes and the reference agree to round-off; the last digits of these
values can change from run to run. The correlation of two modes allows for the
arbitrary complex phase of an SPOD mode.

## Results

![SPOD spectrum](figures/spod_spectrum.png)

At each frequency, SPOD ranks the coherent structures by their energy. The
spectrum shows the leading eigenvalue, the energy of the most energetic
structure, at each of the 129 frequencies, which are `1 / (256 x 0.2) = 0.0195`
apart. The eigenvalues are energies at one frequency, not fractions of the
total energy as in POD.

![SPOD mode 1 at f = 0.176](figures/spod_mode_1_frequency_1.png)
![SPOD mode 1 at f = 0.273](figures/spod_mode_1_frequency_2.png)
![SPOD mode 1 at f = 0.371](figures/spod_mode_1_frequency_3.png)

Each SPOD mode is a complex structure at one frequency. Its real and imaginary
parts show the structure a quarter period apart. The leading modes are
wavepackets along the jet, whose wavelength becomes shorter as the frequency
increases. The images show the grid points, not the physical coordinates: the
grid is stretched in both directions.

## References

- Brès et al., “Importance of the nozzle-exit boundary-layer state in subsonic turbulent jets,” *Journal of Fluid Mechanics* 851, 83–124, 2018, [DOI 10.1017/jfm.2018.476](https://doi.org/10.1017/jfm.2018.476).
- Schmidt et al., “Spectral analysis of jet turbulence,” *Journal of Fluid Mechanics* 855, 953–982, 2018, [DOI 10.1017/jfm.2018.675](https://doi.org/10.1017/jfm.2018.675).
- Towne, Schmidt, and Colonius, “Spectral proper orthogonal decomposition and its relationship to dynamic mode decomposition and resolvent analysis,” *Journal of Fluid Mechanics* 847, 821–867, 2018, [DOI 10.1017/jfm.2018.283](https://doi.org/10.1017/jfm.2018.283).
