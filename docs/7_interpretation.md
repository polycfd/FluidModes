# 7. Interpreting results

Pages 3 to 5 explained how to read the results of each method, and page 6 how to
prepare your own data. This last page puts it together: which method to use for what,
a step-by-step way to analyze your own data, and how to check that a result describes
the flow and not the noise. The guidance here is common practice; none of it replaces
physical judgement about your flow.


## Which method for what?

| If you want … | use |
|---------------|-----|
| the spatial structures ranked by their share of the total energy | [POD](3_pod.md) |
| the frequencies and growth or decay rates of individual structures | [DMD](4_dmd.md) |
| the dominant structures at each frequency of a statistically stationary flow | [SPOD](5_spod.md) |
| to analyze snapshots that are not evenly spaced in time | POD (DMD and SPOD need even spacing) |

The methods complement each other. In the [cylinder wake](../examples/cylinder_wake/),
the first pair of POD modes and the DMD shedding mode describe the same vortex street:
POD tells you that it carries most of the energy, and DMD tells you its frequency.


## A workflow for your own data

### 1. Check the sampling

Before anything else, check that your snapshots can show what you are looking for
([page 2](2_basics.md#sampling)):

- **Fast enough:** about 5 to 10 snapshots per period of the fastest oscillation that
  matters, and no strong oscillations above the Nyquist frequency $1/(2\Delta t)$. Faster
  ones appear at false, lower frequencies, and no analysis can undo that.
- **Long enough:** at least 10 periods of the slowest oscillation that matters, and many
  more for turbulent flows; for SPOD, enough for a few tens of blocks.
- **Settled:** a simulation first develops from its initial state. Analyze only the
  snapshots after the flow has settled; SPOD in particular assumes that the statistics
  do not change over the record.

### 2. Prepare and look at your data

Write the data as described on [page 6](6_preparing-your-data.md), then look at them
before analyzing them: plot a few snapshots and the time signals at a few points. Is
there a clear oscillation, a slow drift, sudden jumps, or regions without data? Watch
in particular for:

- **Unevenly spaced snapshots:** DMD and SPOD stop with an error unless every time value
  lies within $0.01\,\Delta t$ of an even grid
  ([Evenly spaced snapshots](6_preparing-your-data.md#evenly-spaced-snapshots)).
- **Effects of the measurement:** camera vibration, a flickering light, or a slow drift
  of the brightness change whole frames at once and can appear as strong modes that are
  not part of the flow.
- **Different variables and non-uniform grids:** FluidModes weights every value equally,
  so variables with large values or regions with many grid points dominate the results
  ([page 6](6_preparing-your-data.md#different-variables-non-uniform-grids-and-masks)).

### 3. Start with POD

POD needs no settings and shows the structure of the data at a glance
([page 3](3_pod.md#reading-the-results)):

- How many modes carry most of the energy? A few, or many?
- Do the modes come in pairs of nearly equal energy? Then they describe travelling
  structures ([page 2](2_basics.md#travelling-and-standing-waves)).
- Are the coefficients periodic? Then you can read their frequency directly, as below.

The frequency of a POD coefficient follows from its Fourier transform, which splits the
coefficient into oscillations at the frequencies $0, 1/T, 2/T, \dots$ for a record of
length $T$. This snippet prints the strongest of them for mode 1:

```python
import numpy as np

table = np.loadtxt("pod_output/coefficients.csv", delimiter=",", skiprows=1, ndmin=2)
time, a1 = table[:, 0], table[:, 1]            # time and coefficient of mode 1
dt = time[1] - time[0]                         # the snapshots are evenly spaced
power = np.abs(np.fft.rfft(a1)) ** 2           # how strongly each frequency is present
frequencies = np.fft.rfftfreq(a1.size, dt)     # 0, 1/T, 2/T, ... for a record of length T
strongest = np.argmax(power[1:]) + 1           # skip frequency 0, the mean of a1
print(f"mode 1 oscillates mainly at {frequencies[strongest]:.4g}, "
      f"resolution {frequencies[1]:.3g}")
```

For the first example, it gives 1 Hz, with a resolution of 0.05 Hz; for the cylinder
wake, 0.1656, with a resolution of 0.033.

### 4. Find the frequencies with DMD or SPOD

- **A clean, periodic flow,** for example a laminar wake or a simulation without noise:
  use [DMD](4_dmd.md). Choose the rank with the recipe in
  [Choosing the rank](4_dmd.md#choosing-the-rank): two modes per oscillation and one
  for the mean. Avoid DMD without `--rank`, which produces spurious modes, and
  `--subtract-mean` without `--rank`, which only returns the frequencies of the record
  length ([Mean subtraction](4_dmd.md#mean-subtraction)).
- **A turbulent or noisy, statistically stationary flow:** use [SPOD](5_spod.md), with
  the block size chosen as in [Choosing the block size](5_spod.md#choosing-the-block-size).

Keep in mind that POD and SPOD subtract the mean by default and DMD does not, and that
DMD does not find standing oscillations ([page 4](4_dmd.md#good-to-know)): if a
frequency that you expect is missing, look at the POD coefficients or an SPOD spectrum.

### 5. Cross-check

A result is more trustworthy when independent views agree:

- **The same frequency from two methods:** for the cylinder wake, the POD coefficients
  give 0.1656 and DMD gives 0.1654, within the resolution of 0.033 of the coefficient
  spectrum.
- **Physical plausibility:** does the frequency match what is known for the flow, such
  as a Strouhal number ([page 2](2_basics.md#sampling))? Do the mode shapes make physical
  sense, rather than showing small-scale scatter?
- **Comparisons with other programs or publications:** SPOD eigenvalues are normalized
  differently in different programs; convert them as described in
  [Eigenvalue scaling](5_spod.md#eigenvalue-scaling-reference) before you compare.

### 6. Test the robustness

Results that describe the flow change little when the analysis changes a little:

- change the DMD rank by 2, or the SPOD block size;
- analyze the first and the second half of the record separately.

Frequencies, growth rates, and mode shapes that change noticeably are not reliable;
record longer, sample faster, or reduce the noise.


## What the methods need

FluidModes refuses to run without the following. They are the minimum for the
computation; meaningful results need considerably more data (step 1).

- **All methods:** data that vary. With mean subtraction, at least one degree of freedom
  must change in time; without it, at least one value must be non-zero.
- **POD:** at least one snapshot; with mean subtraction (the default), at least two.
- **DMD:** at least two snapshots, evenly spaced in time.
- **SPOD:** at least two degrees of freedom; evenly spaced snapshots; an even block size
  $N_b$ with $4 \le N_b \le n_t$; an overlap that leaves at least one new snapshot per
  block; a block size and overlap that give at least two blocks; and at most
  $\min(n_\mathrm{blocks}, n_\mathrm{dof})$ saved modes. If FluidModes reports "SPOD
  block size and overlap must produce at least two blocks.", the record is too short for
  the chosen block size: use a longer record, a smaller `--block-size`, or a larger
  `--overlap`.


## Further reading

This is the end of the guide. For more depth, the overview by [Taira et al. (2017)](https://doi.org/10.2514/1.J056060)
and the SPOD guide by [Schmidt & Colonius (2020)](https://doi.org/10.2514/1.J058809), listed on the [POD](3_pod.md#further-reading)
and [SPOD](5_spod.md#further-reading) pages, are good next steps. The
[validation examples](../README.md#validation-examples) show FluidModes on three real
flows.
