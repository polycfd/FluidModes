# Cylinder wake from PIV: POD and DMD

This example applies POD and DMD to velocity fields of the flow past a cylinder
at `Re = 413`, measured with particle image velocimetry (PIV) by J. Shang and
J. Tu. The results of FluidModes are checked against an independent
calculation with NumPy.

## Data

Download `cylinder_vel.mat` from
[Zenodo, DOI 10.5281/zenodo.20765567](https://doi.org/10.5281/zenodo.20765567)
and place it in the `data/` folder of this example. The dataset is licensed
under CC BY 4.0. It holds the velocity components `u` and `v` on `135 x 80`
grid points in 8000 snapshots, acquired at 20 Hz in a water channel, in the
mid-span plane of a cylinder of finite length. Values that are zero in every
snapshot mark the regions that the laser does not illuminate: the cylinder and
its shadow. Along the edge of the shadow and at a few other points, single
vectors are zero in only some snapshots (0.006 % of all values); the example
keeps them as they are. This example uses the first 2000 snapshots; [Tu et al. (2014)](https://doi.org/10.1007/s00348-014-1805-6) also analyze a series of 2000 snapshots of this data set.

## Run

From this folder:

```bash
python prepare_data.py
fluidmodes pod data/piv.csv --digits 17 --output results/pod --figures results/figures
fluidmodes dmd data/piv.csv --rank 12 --digits 17 --output results/dmd --figures results/figures
python reference.py
python compare.py
```

- `prepare_data.py` writes the snapshots to `data/piv.csv`, one snapshot per
  row: the `135 x 80` values of `u`, followed by those of `v`. The time is in
  seconds, `0.05` s apart.
- POD analyzes the fluctuations about the temporal mean, the default of
  `fluidmodes pod`. DMD analyzes the snapshots as they are, at rank 12, a
  choice of this example; Tu et al. do not state a DMD rank.
- `--digits 17` writes the CSV results with all their digits, for the
  comparison.
- This example shows the POD energies and the DMD eigenvalues, but not the
  modes. Each mode holds `u` followed by `v`;
  [Preparing your data](../../docs/6_preparing-your-data.md#turning-modes-back-into-fields)
  shows how to plot the two parts.
- `reference.py` computes POD and exact DMD directly with NumPy, without
  FluidModes, and `compare.py` prints the differences between the two.

## Validation

`compare.py` prints:

```text
POD
  singular values, largest difference relative to the first: 1.0e-14
  energy fractions, largest difference: 1.1e-16
  modes 1 to 10, largest 1 - correlation: 8.9e-16
DMD
  eigenvalues, largest difference: 1.8e-15
  growth rates, largest difference: 3.6e-14
  frequencies, largest difference: 1.3e-15
  modes 1 to 12, largest 1 - correlation: 4.1e-15
```

FluidModes and the reference agree to round-off; the last digits of these
values can change from run to run. The growth rates are in 1/s and the
frequencies in Hz. The correlation of two modes allows for the arbitrary sign
of a POD mode and the arbitrary complex phase of a DMD mode.

## Results

![POD energy spectrum](figures/pod_energy.png)

The spectrum shows all 2000 POD modes. Modes 1 and 2, at the far left, form a
pair of nearly equal energy and hold 64.2 % of the fluctuation energy, as
expected for the periodic vortex shedding.

![DMD eigenvalues](figures/dmd_eigenvalues.png)

The DMD eigenvalues lie on or just inside the unit circle: apart from the mean
flow, the structures decay slowly. In `results/dmd/eigenvalues.csv`, the oscillating pair with the
largest amplitude has the frequencies `±0.897` Hz, close to the vortex-shedding
frequency of `0.889` Hz reported by [Tu et al. (2014)](https://doi.org/10.1007/s00348-014-1805-6). The mode with the
frequency `0` and the largest amplitude represents the mean flow, because DMD
analyzes the snapshots without subtracting their mean.

## References

- Tu, Rowley, Kutz, and Shang, “Spectral analysis of fluid flows using
  sub-Nyquist-rate PIV data,” *Experiments in Fluids* 55, 1805, 2014,
  [DOI 10.1007/s00348-014-1805-6](https://doi.org/10.1007/s00348-014-1805-6).
- Shang and Tu, “Particle image velocimetry (PIV) data of flow past a
  cylinder,” Zenodo, 2026,
  [DOI 10.5281/zenodo.20765567](https://doi.org/10.5281/zenodo.20765567).
