# 4. DMD: dynamic mode decomposition

DMD answers the question: **which spatial patterns in my data oscillate, at which
frequencies, and do they grow or decay?** Like POD, it describes the snapshots as a sum
of fixed patterns with changing strengths ([page 2](2_basics.md)). Unlike POD, it gives
every mode the simplest possible time dependence: an oscillation at a single frequency
whose amplitude grows or decays exponentially. On [page 1](1_getting-started.md), DMD
found the frequencies of the two waves of the example. This page explains how DMD finds
frequencies and growth rates, how to run it on your own data, and how to read its
results.


## DMD in a nutshell

| | |
|---|---|
| **You provide** | Snapshots that are evenly spaced in time and in their correct order |
| **You get** | Spatial **modes**, each with a **frequency**, a **growth rate**, and an **amplitude** |
| **Use it to** | Identify oscillations and instabilities, measure their frequencies, and see whether they grow or decay |
| **Keep in mind** | DMD modes are complex and not ranked by importance (see [Which modes are meaningful?](#which-modes-are-meaningful)), and DMD does not find standing oscillations (see [Good to know](#good-to-know)) |


## The first example, revisited

On page 1, DMD was asked for four modes and found the frequencies ±1 Hz and ±2.5 Hz with
growth rates close to zero. Here is how these results come about.

**Four modes for two waves.** DMD needs two modes for every oscillation, one at $+f$ and
one at $-f$ ([page 2](2_basics.md#oscillations-as-complex-numbers)). The example has two
waves and practically no mean, so four modes describe it.

**Each mode has an eigenvalue.** Each mode changes from one snapshot to the next by a
complex factor $\lambda$, its **eigenvalue**: its size is multiplied by $\lvert\lambda\rvert$,
and it advances in its cycle by the angle of $\lambda$. With 16 snapshots per second,
wave 1 advances by $360° \times 1\,\mathrm{Hz} / 16 = 22.5°$ per snapshot, and wave 2 by
$56.25°$. Their eigenvalue sizes are 0.9999 and 0.9995: almost exactly 1, so the waves
neither grow nor decay. The plot `example_dmd/figures/dmd_eigenvalues.png` of page 1
shows these four eigenvalues as points on the unit circle, at $\pm 22.5°$ and
$\pm 56.3°$.

**Each mode has an amplitude.** The columns `amplitude_magnitude`, `amplitude_real`, and
`amplitude_imag` of `eigenvalues.csv` give the **amplitude** $b_k$ of each mode, a
complex number whose size says how strongly the mode is present in the first snapshot.
(This is DMD's own quantity, not the amplitude $A$ of an oscillation on page 2.) The
modes here have unit length, and the amplitudes are 4.0 for wave 1 and 2.0 for wave 2,
in the ratio of the wave amplitudes, $1 : 0.5$. (Each of the two modes of a pair carries one of the two complex parts of its
wave, as in $\cos\alpha = \tfrac{1}{2}e^{i\alpha} + \tfrac{1}{2}e^{-i\alpha}$ on
[page 2](2_basics.md#oscillations-as-complex-numbers). For a wave of amplitude $A$, such
a part has the size $A/2$ at every probe, and so $\tfrac{A}{2}\sqrt{64} = 4A$ over the
64 probes.)


## A real flow: the wake behind a cylinder

The [cylinder-wake example](../examples/cylinder_wake/) applies DMD with 21 modes to the
vorticity field behind a cylinder at Reynolds number 100, with snapshots every 0.2 time
units. The figures below are drawn by FluidModes; the example's README gives the
commands. The eigenvalue plot shows the 21 eigenvalues $\lambda$ in the complex plane,
together with the unit circle (dashed):

![DMD eigenvalues of the cylinder wake](../examples/cylinder_wake/figures/dmd_eigenvalues.png)

All eigenvalues lie on the unit circle, so none of the modes noticeably grows or
decays: the wake has settled into a periodic state. The eigenvalue at $\lambda = 1$
does not oscillate; it represents the time-averaged wake, because the example does not
subtract the mean. The other 20 eigenvalues form 10 pairs, mirrored about the horizontal
axis. Each pair is one real oscillation, and its frequency follows from the angle of the
eigenvalue: the pair closest to $\lambda = 1$ is the vortex shedding at $f = 0.1654$ (in
the simulation's time units), and the other pairs are its harmonics, the multiples
$2f, 3f, \dots, 10f$. So 21 modes are one for the mean and two for each of the 10
oscillations. The simulation measures lengths in cylinder diameters $D$ and velocities
in units of the flow speed $U$, so this frequency is the Strouhal number $fD/U$
([page 2](2_basics.md#sampling)), and 0.165 agrees with measurements of vortex shedding
behind a cylinder at this Reynolds number.

The **shedding mode**, mode 10 in the example's run, is complex. As in the POD figures
of [page 3](3_pod.md#a-real-flow-the-wake-behind-a-cylinder), the flow goes from left to
right, the white disc is the cylinder, and the axes count the grid points. Its real and
imaginary parts are two snapshots of the travelling pattern of the vorticity
fluctuations, a quarter of a period apart
([page 2](2_basics.md#oscillations-as-complex-numbers)):

![DMD shedding mode of the cylinder wake](../examples/cylinder_wake/figures/dmd_mode_10.png)

Up to their signs, these two patterns resemble POD modes 1 and 2 of the same flow: the
pair of real POD modes and the one complex DMD mode describe the same travelling vortex
street.


## How DMD works

### A linear model of the dynamics

DMD looks for a matrix $M$ that advances every snapshot to the next one:

```math
x_{j+1} \approx M\,x_j ,
```

where $x_j$ is snapshot $j$, a column of the
[snapshot matrix](3_pod.md#snapshots-and-the-snapshot-matrix). On this page, snapshots
are counted from $j = 0$, so that the first snapshot is $x_0$. The **DMD modes** $\phi_k$
are the eigenvectors of $M$, and the **eigenvalues** $\lambda_k$ are the corresponding
eigenvalues: $M\phi_k = \lambda_k\phi_k$.

Why eigenvectors? Write the first snapshot as a combination of them,
$x_0 = b_1\phi_1 + b_2\phi_2 + \dots + b_r\phi_r$. Each step multiplies $\phi_k$ by
$\lambda_k$, so after $j$ steps

```math
x_j \approx M^j x_0 = \sum_{k=1}^{r} b_k\,\lambda_k^{\,j}\,\phi_k, \qquad j = 0, 1, \dots, n_t - 1 .
```

Each mode keeps its shape, and its strength $b_k\lambda_k^{\,j}$ changes by the same
factor $\lambda_k$ at every step. The **amplitudes** $b_k$ come from the first snapshot.
A complex factor turns the mode's phase by a fixed angle (an oscillation) and multiplies
its size by $\lvert\lambda_k\rvert$ (growth or decay).

Fluid flows are nonlinear, so a linear model is a strong assumption. It is nevertheless
often useful: for flows dominated by periodic behaviour, such as vortex shedding, DMD
modes frequently match the observed frequencies and structures.

### From eigenvalues to frequencies and growth rates

A mode that oscillates at the frequency $f$ and grows or decays with the growth rate $g$
behaves like $e^{g t}\cos(2\pi f t + \theta)$ ([page 2](2_basics.md#growth-and-decay)),
like a mass on a spring with a viscous damper. In complex form, its time dependence is
$e^{(g + 2\pi i f)\,t}$. The snapshots are a time step $\Delta t$ apart, so from one
snapshot to the next, this factor is multiplied by

```math
\lambda = e^{(g + 2\pi i f)\,\Delta t} = e^{g\,\Delta t}\; e^{2\pi i f\,\Delta t} .
```

This is the DMD eigenvalue. Its size $\lvert\lambda\rvert = e^{g\Delta t}$ gives the
growth rate, and its angle, $\arg\lambda = 2\pi f\Delta t$ (in radians, between $-\pi$
and $\pi$), gives the frequency:

```math
g = \frac{\ln\lvert\lambda\rvert}{\Delta t}, \qquad f = \frac{\arg\lambda}{2\pi\,\Delta t} .
```

Here $\Delta t$ is the time step, the mean spacing of the time values. In short:

- $\lvert\lambda\rvert < 1$: the mode **decays** ($g < 0$);
- $\lvert\lambda\rvert = 1$: the mode keeps a constant size ($g = 0$);
- $\lvert\lambda\rvert > 1$: the mode **grows** ($g > 0$);
- the angle of $\lambda$ is how far the mode advances in its cycle per time step.

FluidModes reports $g$ in 1 per time unit and $f$ in cycles per time unit, which are
1/s and Hz if the time values are in seconds. Because the angle lies between $-\pi$ and
$\pi$, the frequencies lie between $-1/(2\Delta t)$ and $1/(2\Delta t)$, the Nyquist
frequency; faster oscillations appear at false, lower frequencies
([aliasing](2_basics.md#sampling)).

### Pairs of modes

FluidModes input is real, so every eigenvalue is either real or one of a
**complex-conjugate pair** $\lambda_k$, $\bar\lambda_k$
([page 2](2_basics.md#oscillations-as-complex-numbers)). The two members of a pair have
the frequencies $+f$ and $-f$, the same growth rate, and complex-conjugate modes and
amplitudes. Together they describe one real oscillation at the frequency $\lvert f\rvert$,
which contributes

```math
b_k\,\lambda_k^{\,j}\,\phi_k + \overline{b_k\,\lambda_k^{\,j}\,\phi_k} = 2\,\mathrm{Re}\!\left(b_k\,\lambda_k^{\,j}\,\phi_k\right)
```

to snapshot $j$. A real positive eigenvalue describes a mode that does not oscillate
($f = 0$); without mean subtraction, the mean field typically appears as such a mode with
$\lambda$ close to 1, as in the cylinder wake. A real negative eigenvalue gives
$f = 1/(2\Delta t)$: the mode changes sign at every time step.

### How FluidModes computes the modes (optional)

*You do not need this section to use FluidModes.* The matrix $M$ has
$n_\mathrm{dof} \times n_\mathrm{dof}$ entries, far too many to compute for large
snapshots. DMD therefore describes the data by their $r$ leading POD modes, builds a
small $r \times r$ version of $M$ for them, and takes its eigenvalues and eigenvectors.
These POD modes are computed from the snapshots as DMD receives them, without a further
mean subtraction: from the full snapshots by default, or from the fluctuations with
`--subtract-mean`. FluidModes uses the *exact DMD* algorithm ([Tu et al. 2014](https://doi.org/10.3934/jcd.2014.1.391))
as implemented in [PyDMD](https://pydmd.github.io/PyDMD/):

1. The snapshots are split into $X_1$ (snapshots $0$ to $n_t - 2$) and $X_2$ (snapshots
   $1$ to $n_t - 1$), so that each column of $X_2$ is the snapshot after the
   corresponding column of $X_1$.
2. The singular value decomposition of $X_1$ is truncated to rank $r$ (see
   [Choosing the rank](#choosing-the-rank)); its $r$ leading left singular vectors are
   the POD modes of $X_1$.
3. The matrix $M$ that best maps $X_1$ to $X_2$, in the least-squares sense, is
   projected onto these $r$ POD modes. The eigenvalues of this $r \times r$ matrix are
   the DMD eigenvalues $\lambda_k$.
4. Its eigenvectors are mapped back to the full space; these are the DMD modes
   $\phi_k$.
5. The amplitudes $b_k$ are fitted, by least squares, to the **first snapshot** only.

This gives $r$ modes, at most $\min(n_\mathrm{dof}, n_t - 1)$. The modes are **not
normalized** to unit length in general; [Which modes are meaningful?](#which-modes-are-meaningful)
explains why this matters.


## Running DMD

```bash
fluidmodes dmd your_data.csv --output dmd_output
```

Here `your_data.csv` stands for your input file; page 6,
[Preparing your data](6_preparing-your-data.md), shows how to write it. DMD needs at
least two snapshots, evenly spaced in time and in their correct order. The options are:

| Option | Effect |
|--------|--------|
| `--rank R` | Use the `R` leading POD modes of the data to fit the model, giving `R` DMD modes (between 1 and $\min(n_\mathrm{dof}, n_t - 1)$). Without it, all are used. `fluidmodes dmd --help` calls `R` the *SVD truncation rank* (step 2 of [the algorithm](#how-fluidmodes-computes-the-modes-optional)). |
| `--subtract-mean` | Model the fluctuations about the temporal mean instead of the full snapshots; read [Mean subtraction](#mean-subtraction) first. |
| `--plot-modes 1 2 …` | Plot the real and imaginary parts of the listed modes. |
| `--dt DT` | Time step between frames; required for PNG input. |
| `--grid-shape NY NX` | The grid size of the fields in a table or NPZ file, so that modes are plotted as images (see [Preparing your data](6_preparing-your-data.md#fields-on-a-grid)); NPZ files of 2-D fields carry their grid. |
| `--output DIR` | Output directory, which must not exist yet (default: `dmd_output`). |
| `--figures DIR` | Directory for the plots (default: `figures/` in the output directory), as for [POD](3_pod.md#running-pod). |
| `--digits D` | Significant digits of the results in `eigenvalues.csv`, from 1 to 17 (default: 8). |

For example, for a sequence of PNG images with 5 modes, plotting modes 1 and 2 (which
modes matter is only known after a run; see
[Which modes are meaningful?](#which-modes-are-meaningful)):

```bash
fluidmodes dmd frames/*.png --dt 0.001 --rank 5 --plot-modes 1 2 --output dmd_output
```

### Choosing the rank

The rank is the number of DMD modes, and it is the most important choice in DMD. A
starting point:

1. **Count what you expect:** two modes for every oscillation, and one more for the mean
   unless you subtract it. The first example has two waves and practically no mean: 4.
   The cylinder wake has a mean and the shedding with 9 harmonics: $1 + 2 \times 10 = 21$.
2. **Check with POD:** run [POD](3_pod.md) with `--no-subtract-mean` (matching DMD's
   default) and look at its energy spectrum. Modes beyond the point where it drops to the
   noise level hold only noise, so the rank should not be larger than the number of
   modes before the drop.
3. **Check the result:** increase the rank by 2. The frequencies and growth rates of the
   modes that matter should change little, and the additional modes should look like
   noise. With `--rank 6`, the first example gives the same two waves, plus a pair at
   6.26 Hz that decays within a fraction of a second (growth rate −52 per second): noise.

**Noisy data.** In measured data, the POD spectrum often falls smoothly, without a clear
drop, and step 2 sets no useful limit. Then rely on step 3: start with the count of step
1, increase the rank by 2 at a time, and trust only what stays the same. In the
[PIV example](../examples/experimental_cylinder_piv/), measured vortex shedding behind a
cylinder, the strongest oscillating pair (listed first by the snippet under
[Which modes are meaningful?](#which-modes-are-meaningful), after the mean) lies between
0.88 and 0.90 Hz for each of the ranks 4, 6, …, 16: this frequency is reliable. Its
growth rate, however, changes between −0.004 and −0.06 per second, and from rank 6 on, a
second pair appears between 0.85 and 0.87 Hz, which moves with the rank: these details
are not reliable.

Without `--rank`, DMD returns $\min(n_\mathrm{dof}, n_t - 1)$ modes and fits the model
to every direction of the data, also to those that hold only noise or, in clean data
with few structures, only rounding errors. These produce spurious modes, which can even
appear to grow. For example, 30 snapshots of two clean travelling waves at 50 points
give 29 modes without `--rank`, some of them growing; with `--rank 4`, DMD finds exactly
the two waves. In rare cases, such a direction gives an eigenvalue of exactly zero,
whose growth rate and frequency are undefined; FluidModes then stops with an error. Set
or reduce `--rank`, or check the input data.

### Mean subtraction

Mean subtraction is **off by default** for DMD. Without it, DMD models the full
snapshots, and the mean field appears as a non-oscillating mode with $\lambda$ close to
1, as in the cylinder wake.

`--subtract-mean` makes DMD model the fluctuations about the temporal mean. **Always set
`--rank` together with it.** Without truncation, and if the first $n_t - 1$ fluctuation
snapshots are linearly independent, which is common when $n_\mathrm{dof} > n_t$, DMD
returns $n_t - 1$ eigenvalues exactly on the unit circle, at the frequencies

```math
f = \pm\frac{k}{n_t\,\Delta t}, \qquad k = 1, 2, \dots, \left\lfloor \frac{n_t - 1}{2} \right\rfloor ,
```

and, if $n_t$ is even, also at $f = 1/(2\Delta t)$. These are simply the multiples of
one over the record length, the frequencies of a discrete Fourier transform of the
record ([Chen, Tu & Rowley 2012](https://doi.org/10.1007/s00332-012-9130-9)). They are fixed by the record length rather than by the
flow, and all growth rates are zero, whatever the flow actually does.


## Reading the results

### Output files

All `.npy` files except `mean.npy` contain complex numbers.

| File | Contents |
|------|----------|
| `eigenvalues.csv` | One row per mode: eigenvalue, growth rate, frequency, and amplitude (columns below) |
| `eigenvalues.npy` | The eigenvalues $\lambda_k$ |
| `modes.npy` | The modes as columns of an array with $n_\mathrm{dof}$ rows; column `k − 1` is mode `k` |
| `amplitudes.npy` | The amplitudes $b_k$ |
| `dynamics.npy` | The strength $b_k \lambda_k^{\,j}$ of each mode over time: one row per mode, one column per snapshot |
| `reconstruction.npy` | `modes @ dynamics`, plus the mean if it was subtracted: the DMD approximation of the snapshots |
| `mean.npy` | The temporal mean; only written with `--subtract-mean` |
| `figures/dmd_eigenvalues.png` | The eigenvalues $\lambda_k$ in the complex plane, with the unit circle |
| `figures/dmd_mode_k.png` | Real and imaginary parts of mode `k`, for each `k` given to `--plot-modes` |

The columns of `eigenvalues.csv` are `mode` (the mode number, from 1),
`eigenvalue_real` and `eigenvalue_imag`, `growth_rate_per_input_time` ($g$),
`frequency_cycles_per_input_time` ($f$), and `amplitude_magnitude`, `amplitude_real`, and
`amplitude_imag` ($b_k$). They have 8 significant digits, or as many as `--digits` sets;
the `.npy` files hold the full precision.

The reconstruction is complex, but for real input its imaginary part is zero up to
rounding errors, so its real part is the approximation of the data:

```python
import numpy as np

approximation = np.load("dmd_output/reconstruction.npy").real   # n_dof rows, n_t columns
```

### The eigenvalue plot

- **On the unit circle:** the mode neither grows nor decays. For a flow in a
  statistically stationary or periodic state, the physically relevant modes are expected
  close to the circle.
- **Inside the circle:** the mode decays. Modes far inside decay within a few time steps;
  they can be physical transients, but also noise.
- **Outside the circle:** the mode grows. This can be physical, for example while an
  instability develops, but noise can also produce spurious growing modes, particularly
  without `--rank`.

The angle of an eigenvalue from the positive real axis sets its frequency. Eigenvalues
near $+1$ have frequencies near zero, and eigenvalues near $-1$ have frequencies near
the Nyquist frequency. Eigenvalues in the upper half of the plane have positive
frequencies; their conjugates in the lower half have the corresponding negative ones.

### Mode plots

Because the modes are complex, a mode plot shows the real and imaginary parts
separately: one above the other for images wider than tall, otherwise side by side. For
an oscillating mode, they are two snapshots of the same structure a quarter of a period
apart ([page 2](2_basics.md#oscillations-as-complex-numbers)).

### Which modes are meaningful?

DMD returns as many modes as the rank, and not all of them describe the flow.
FluidModes numbers the modes in the order in which the eigenvalue solver returns them, so
mode 1 is *not necessarily* the most important mode, and on another computer the same
mode may have another number. Useful indicators, none of them conclusive on its own, are:

1. **Small growth rate:** for a statistically stationary or periodic flow, the eigenvalue
   lies close to the unit circle.
2. **Large contribution:** the mode's size times its strength, averaged over the
   record, is large compared with that of other modes. The amplitude $b_k$ alone is not
   enough, for two reasons: the modes are not normalized to unit length, and the
   amplitudes are fitted to the first snapshot, so a quickly decaying mode can have a
   large amplitude yet contribute little over the record.
3. **A smooth mode shape** that makes physical sense, rather than small-scale scatter.
4. **Robustness:** the frequency and the mode shape change little when `--rank` is
   changed or a different part of the record is analyzed.

An oscillating mode always comes with its conjugate partner, and the two count as one
physical structure. A mode with a real eigenvalue has no partner.

This snippet lists the six modes with the largest contribution over the record,
counting each pair once:

```python
import numpy as np

table = np.loadtxt("dmd_output/eigenvalues.csv", delimiter=",", skiprows=1, ndmin=2)
modes = np.load("dmd_output/modes.npy")
dynamics = np.load("dmd_output/dynamics.npy")        # b_k * lambda_k**j: one row per mode

mode_number = table[:, 0].astype(int)
growth_rate = table[:, 3]
frequency = table[:, 4]
# Size of each mode's contribution, as a root mean square over the whole record:
contribution = np.linalg.norm(modes, axis=0) * np.sqrt(np.mean(np.abs(dynamics) ** 2, axis=1))

# The six largest, counting each pair once (its member with f >= 0):
ranked = [i for i in np.argsort(contribution)[::-1] if frequency[i] >= 0]
for i in ranked[:6]:
    print(f"mode {mode_number[i]}: f = {frequency[i]:.4g}, "
          f"growth rate = {growth_rate[i]:.4g}, contribution = {contribution[i]:.4g}")
```

For the cylinder wake, it lists the mean (mode 9, $f = 0$), the shedding (mode 10,
$f = 0.1654$), and its first four harmonics. For the first example analyzed without
`--rank`, which gives 64 modes, it lists the two waves first, with contributions of 4.0
and 1.9, far ahead of the noise modes, whose contributions are 0.06 or less.

The numbers of the modes that matter are therefore only known after a run. To plot them,
run DMD again with the same input and `--rank`, with their numbers in `--plot-modes` and
a new `--output`; on the same computer, the modes are numbered in the same way. Or plot
the real and imaginary parts of `modes[:, k - 1]` yourself, as shown in
[Turning modes back into fields](6_preparing-your-data.md#turning-modes-back-into-fields).


## Good to know

- **Standing oscillations are not found.** An oscillation with a single fixed spatial
  pattern, such as a standing wave $\phi(x)\cos(2\pi f t)$, is invisible to standard DMD.
  All its snapshots are multiples of the same pattern, and a linear model that maps
  multiples of one pattern onto each other can only make it grow, decay, or flip its
  sign at every step, not oscillate. Travelling structures, such as the waves of the
  first example or a vortex street, involve at least two patterns
  ([page 2](2_basics.md#travelling-and-standing-waves)) and are found. If a frequency you
  expect is missing, check the [POD coefficients](3_pod.md#the-frequency-of-a-coefficient)
  or an SPOD spectrum.
- **All columns count equally,** as for POD ([page 3](3_pod.md#good-to-know)).
- **A warning from PyDMD.** For some data, PyDMD prints a `UserWarning` about the
  *condition number* of the input data. It means that some directions of the data hold
  far less than others, as in clean data or data dominated by the mean; these are the
  directions that `--rank` leaves out ([Choosing the rank](#choosing-the-rank)). The
  cylinder wake gives this warning at rank 21, and its results agree with an independent
  calculation.


## Further reading

- Schmid, P. J. (2010). Dynamic mode decomposition of numerical and experimental data.
  *Journal of Fluid Mechanics*, 656, 5–28.
  [doi:10.1017/S0022112010001217](https://doi.org/10.1017/S0022112010001217) —
  Introduces DMD and demonstrates it on numerical and experimental flow data.
- Tu, J. H., Rowley, C. W., Luchtenburg, D. M., Brunton, S. L. and Kutz, J. N. (2014).
  On dynamic mode decomposition: Theory and applications. *Journal of Computational
  Dynamics*, 1(2), 391–421.
  [doi:10.3934/jcd.2014.1.391](https://doi.org/10.3934/jcd.2014.1.391) — Defines exact
  DMD, the variant used by FluidModes.
- Chen, K. K., Tu, J. H. and Rowley, C. W. (2012). Variants of dynamic mode
  decomposition: Boundary condition, Koopman, and Fourier analyses. *Journal of
  Nonlinear Science*, 22(6), 887–915.
  [doi:10.1007/s00332-012-9130-9](https://doi.org/10.1007/s00332-012-9130-9) — Shows,
  among other results, why DMD of mean-subtracted data reduces to a discrete Fourier
  transform.
- Kutz, J. N., Brunton, S. L., Brunton, B. W. and Proctor, J. L. (2016). *Dynamic Mode
  Decomposition: Data-Driven Modeling of Complex Systems*. SIAM.
  [doi:10.1137/1.9781611974508](https://doi.org/10.1137/1.9781611974508) — A textbook
  on DMD and its variants.
- Taira, K. et al. (2017). Modal analysis of fluid flows: An overview. *AIAA Journal*,
  55(12), 4013–4041. [doi:10.2514/1.J056060](https://doi.org/10.2514/1.J056060).
- [PyDMD documentation](https://pydmd.github.io/PyDMD/) — The library FluidModes uses to
  compute DMD.

**Next: [5. SPOD](5_spod.md)**
