# 7. Interpreting results

Pages 3 to 5 explained how to read the results of each method, and page 6 how to
prepare your own data. This last page puts it together: which method to use for what,
a step-by-step way to analyze your own data, how to check that a result describes the
flow and not the noise, and a worked example on measured data. The guidance here is
common practice; none of it replaces physical judgement about your flow.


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
before analyzing them: plot a few snapshots and the time signals at a few points, as in
[Looking at your data](6_preparing-your-data.md#looking-at-your-data). Is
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
- Are the coefficients periodic? Then read their frequency as shown in
  [The frequency of a coefficient](3_pod.md#the-frequency-of-a-coefficient): for the
  cylinder wake, 0.1656.

### 4. Find the frequencies with DMD or SPOD

- **A clean, periodic flow,** for example a laminar wake or a simulation without noise:
  use [DMD](4_dmd.md). Choose the rank with the recipe in
  [Choosing the rank](4_dmd.md#choosing-the-rank): two modes per oscillation and one
  for the mean. Avoid DMD without `--rank`, which produces spurious modes, and
  `--subtract-mean` without `--rank`, which only returns the frequencies of the record
  length ([Mean subtraction](4_dmd.md#mean-subtraction)).
- **Measured or noisy data with a few dominant oscillations,** for example a laminar
  wake measured with PIV: DMD and SPOD both find the frequencies, as the
  [worked example](#a-worked-example-measured-vortex-shedding) below shows. For DMD,
  follow the procedure for noisy data in [Choosing the rank](4_dmd.md#choosing-the-rank)
  and trust only what stays the same when the rank changes.
- **A turbulent, statistically stationary flow,** with energy spread over many
  frequencies: use [SPOD](5_spod.md), with the block size chosen as in
  [Choosing the block size](5_spod.md#choosing-the-block-size). DMD fits one model to
  the whole record, and its modes can then be sensitive to the noise.

Keep in mind that POD and SPOD subtract the mean by default and DMD does not, and that
DMD does not find standing oscillations ([page 4](4_dmd.md#good-to-know)): if a
frequency that you expect is missing, look at the
[POD coefficients](3_pod.md#the-frequency-of-a-coefficient) or an SPOD spectrum.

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
  [Eigenvalue scaling](5_spod.md#eigenvalue-scaling) before you compare.

### 6. Test the robustness

Results that describe the flow change little when the analysis changes a little:

- change the DMD rank by 2, or the SPOD block size;
- analyze the first and the second half of the record separately.

Frequencies, growth rates, and mode shapes that change noticeably are not reliable;
record longer, sample faster, or reduce the noise.


## A worked example: measured vortex shedding

The [PIV example](../examples/experimental_cylinder_piv/) holds velocity fields measured
behind a cylinder in a water channel: noisy data with one dominant oscillation, close to
what you may record yourself. In the example's folder, after `python prepare_data.py`,
these commands run the three methods:

```bash
fluidmodes pod data/piv.csv --rank 50 --output piv_pod
fluidmodes dmd data/piv.csv --rank 12 --output piv_dmd
fluidmodes spod data/piv.csv --block-size 128 --output piv_spod
```

`--rank 50` keeps the energy spectrum readable; the energy fractions remain shares of
the total energy of all 2000 modes. The six steps above then give:

1. **Sampling:** 20 snapshots per second, so the Nyquist frequency is 10 Hz. The vortex
   shedding, at about 0.9 Hz, gets about 22 snapshots per period, and the 2000
   snapshots, 100 seconds, cover about 90 periods.
2. **Preparation:** each row holds the `u` and `v` values of a uniform grid of 135 × 80
   points ([page 6](6_preparing-your-data.md#turning-modes-back-into-fields) plots them
   as fields). Both have the same units, so they need no scaling. The cylinder and its
   shadow, where the laser does not light the flow, are zero in every snapshot and do not
   affect the results. Along the edge of the shadow and at a few other points, single
   vectors are zero in only some snapshots, 0.006 % of all values. Such gaps add
   fluctuations that are not in the flow
   ([page 6](6_preparing-your-data.md#different-variables-non-uniform-grids-and-masks)),
   but here too few to matter: interpolating them in time changes the energy share of
   modes 1 and 2 from 64.2 % to 64.3 %.
3. **POD:** modes 1 and 2 form a pair with 64.2 % of the energy: the vortex street.
   After them, the energy fraction drops by a factor of 8 and then decreases smoothly,
   without levelling off. The spectra of the first example and of the cylinder wake
   ([page 3](3_pod.md#a-real-flow-the-wake-behind-a-cylinder)) end in a flat floor of
   noise or rounding errors; here, the measurement noise is spread over all 2000 modes.
   The coefficient of mode 1 oscillates at 0.89 Hz, with a resolution of 0.01 Hz.

   ![POD energy spectrum of the PIV data, modes 1 to 50](figures/interpretation/piv_pod_energy.png)

4. **DMD and SPOD:** following the procedure for noisy data, DMD gives the shedding at
   0.88 to 0.90 Hz for the ranks 4, 6, …, 16 ([page 4](4_dmd.md#choosing-the-rank)),
   and at 0.8975 Hz for rank 12. Unlike those of the simulated cylinder wake on page 4, the
   eigenvalues do not form a clean set of harmonics on the unit circle: they lie on or
   just inside it, with two close pairs near the shedding frequency, at 0.90 and 0.87 Hz.
   Their growth rates change with the rank and are not reliable.

   ![DMD eigenvalues of the PIV data at rank 12](../examples/experimental_cylinder_piv/figures/dmd_eigenvalues.png)

   For SPOD, the recipe of [page 5](5_spod.md#choosing-the-block-size) suggests about
   30 blocks, $N_b \approx 2000/15 \approx 133$. A block size of 128 gives 30 blocks and
   $\Delta f = 1/(128 \times 0.05\,\mathrm{s}) \approx 0.16$ Hz. The spectrum peaks at
   0.94 Hz, and its neighbour at 0.78 Hz reaches 62 % of the peak: the shedding
   frequency lies between the two, and the peak is lower than the energy of the
   shedding ([page 5](5_spod.md#blocks-overlap-and-frequencies)). At the peak, mode 1
   carries 35 times the energy of mode 2: a single structure, the vortex street.
5. **Cross-check:** the POD coefficient (0.89 Hz), DMD (0.88 to 0.90 Hz), and SPOD
   (between 0.78 and 0.94 Hz) agree, each within its resolution, and with the 0.889 Hz
   that [Tu et al. (2014)](https://doi.org/10.1007/s00348-014-1805-6) report for these
   data. With their cylinder diameter of 9.5 mm and flow speed of 4.35 cm/s, the
   Strouhal number is $fD/U \approx 0.19$, close to the 0.2 of
   [page 2](2_basics.md#sampling).
6. **Robustness:** analyzed separately, the two halves of the record give 0.90 and
   0.88 Hz from the POD coefficient (resolution 0.02 Hz), 0.889 and 0.899 Hz from DMD at
   rank 12, and the SPOD peak at 0.94 Hz in both: the frequency is reliable. The share of
   POD modes 1 and 2 in the energy, however, is 71 % in the first half and 57 % in the
   second: it depends on the part of the record analyzed and is less reliable than the
   frequency.

For noisy data with one dominant oscillation, all three methods thus find its
frequency; growth rates, weaker modes, and exact energy shares need more care.


## What the methods need

Without the following, the analysis stops with an error. They are the minimum for the
computation; meaningful results need considerably more data (step 1).

- **All methods:** data that vary. With mean subtraction, at least one degree of freedom
  must change in time; without it, at least one value must be non-zero.
- **POD:** at least one snapshot; with mean subtraction (the default), at least two.
- **DMD:** at least two snapshots, evenly spaced in time.
- **SPOD:** evenly spaced snapshots, at least two degrees of freedom, and a block size
  and overlap that fit the record; [Running SPOD](5_spod.md#running-spod) lists the exact
  conditions and what to do if one is not met.


## Further reading

This is the end of the guide. For more depth, the overview by [Taira et al. (2017)](https://doi.org/10.2514/1.J056060)
and the SPOD guide by [Schmidt & Colonius (2020)](https://doi.org/10.2514/1.J058809), listed on the [POD](3_pod.md#further-reading)
and [SPOD](5_spod.md#further-reading) pages, are good next steps. The
[validation examples](../README.md#validation-examples) show FluidModes on three real
flows.
