# Interpreting results

Each method page explains how to read its own output:

- [POD: Reading the results](pod.md#reading-the-results) — energy spectrum, mode shapes,
  coefficients, mode pairs, and how many modes to keep;
- [DMD: Reading the results](dmd.md#reading-the-results) — eigenvalue plot, mode plots,
  and which modes are meaningful;
- [SPOD: Reading the results](spod.md#reading-the-results) — spectrum, modes, and
  zero-energy modes.

This page compares the methods and collects the pitfalls that apply to all of them. The
guidance here is common practice; none of it replaces physical judgement about your
flow.


## Choosing between the methods

| If you want … | use |
|---------------|-----|
| the spatial structures ranked by their share of the total energy | POD |
| the frequencies and growth or decay rates of individual structures | DMD |
| the dominant structures at each frequency of a statistically stationary flow | SPOD |
| to analyze snapshots that are not evenly spaced in time | POD (DMD and SPOD need even spacing) |

The methods complement each other. In a periodic flow such as the
[cylinder wake](../examples/cylinder_wake/), the leading pair of POD modes and the DMD
shedding mode describe the same vortex street: POD tells you that it carries most of the
energy, DMD tells you its frequency.


## What the methods need

FluidModes enforces the following minimum requirements. They are the minimum for the
computation to run; meaningful results usually need considerably more data.

- **All methods:** data that vary. With mean subtraction, at least one degree of freedom
  must change in time; without it, at least one value must be non-zero.
- **POD:** at least one snapshot; with mean subtraction (the default), at least two.
- **DMD:** at least two snapshots, evenly spaced in time.
- **SPOD:** at least two degrees of freedom; evenly spaced snapshots; an even block size
  $N_b$ with $4 \le N_b \le n_t$; an overlap that leaves at least one new snapshot per
  block; a block size and overlap that give at least two blocks; and at most
  $\min(n_\mathrm{blocks}, n_\mathrm{dof})$ saved modes.


## Common pitfalls

**Unevenly spaced snapshots.** DMD and SPOD stop with an error unless every time value
lies within $0.01\,\Delta t$ of an even grid with the mean spacing $\Delta t$ (see
[Evenly spaced snapshots](preparing-your-data.md#evenly-spaced-snapshots)). Rounded time columns are
accepted; missing or irregularly spaced snapshots are not. Resample such data to an even
time step first. POD does not need even spacing.

**Different mean-subtraction defaults.** POD and SPOD subtract the temporal mean by
default; DMD does not. When you compare results of different methods, make sure they
analyze the same data.

**Mean subtraction in DMD.** Without `--rank`, DMD of mean-subtracted data can reduce to
a discrete Fourier transform of the record, with all eigenvalues on the unit circle at
frequencies set by the record length (see [DMD: Mean subtraction](dmd.md#mean-subtraction)).

**No `--rank` for noisy DMD data.** Without `--rank`, DMD uses all directions of the
data, including those dominated by noise, which produces spurious modes. Choose the rank
from a POD energy spectrum (see [DMD: Choosing the rank](dmd.md#choosing-the-rank)).

**Number of DMD modes.** DMD pairs each snapshot with the next one, so it uses $n_t - 1$
pairs and returns at most $\min(n_\mathrm{dof}, n_t - 1)$ modes.

**Standing oscillations in DMD.** Standard DMD does not find an oscillation with a single
fixed spatial pattern, such as a standing wave (see [DMD: Good to know](dmd.md#good-to-know)).
Check the POD coefficients or an SPOD spectrum if a frequency you expect is missing.

**Too few SPOD blocks.** The error "SPOD block size and overlap must produce at least two
blocks." means that the record is too short for the chosen block size and overlap. Use a
longer record, a smaller `--block-size`, or a larger `--overlap`.

**Comparing SPOD values with publications.** FluidModes' SPOD eigenvalues are not power
spectral densities. Convert them before comparing with published spectra (see
[SPOD: Eigenvalue scaling](spod.md#eigenvalue-scaling)).

**Unscaled, unweighted data.** FluidModes weights every degree of freedom equally and
does not rescale variables. Variables with large values, or regions with many grid
points, therefore dominate the results (see
[Different variables, non-uniform grids, and masks](preparing-your-data.md#different-variables-non-uniform-grids-and-masks)).

**Complex outputs.** DMD modes, amplitudes, dynamics and reconstruction, and SPOD modes,
are complex numbers. For real input, the DMD reconstruction has a negligible imaginary
part; use its real part as the approximation of the data.
