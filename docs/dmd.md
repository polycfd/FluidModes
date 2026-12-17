# Dynamic Mode Decomposition (DMD)

DMD answers the question: **which spatial patterns in my data oscillate, at which
frequencies, and do they grow or decay?** Each DMD mode evolves in the simplest possible
way: it oscillates at a single frequency while its amplitude grows or decays
exponentially.

Where [POD](pod.md) ranks patterns by energy, DMD sorts the dynamics into frequencies
and growth rates. If you are new to modal analysis, read the POD page first.


## DMD in a nutshell

| | |
|---|---|
| **You provide** | Snapshots that are evenly spaced in time and in their correct order |
| **You get** | Spatial **modes**, each with a **frequency**, a **growth rate**, and an **amplitude** |
| **Use it to** | Identify oscillations and instabilities, measure their frequencies, and see whether they grow or decay |
| **Keep in mind** | DMD modes are complex-valued and not ranked by importance; see [Which modes are meaningful?](#which-modes-are-meaningful) |


## An example: vortex shedding behind a cylinder

The [cylinder-wake example](../examples/cylinder_wake/) applies DMD with 21 modes to the
vorticity field behind a cylinder at Reynolds number 100, with snapshots every 0.2 time
units. Each mode has a complex **eigenvalue** $\lambda$, plotted here by FluidModes in
the complex plane:

![DMD eigenvalues of the cylinder wake](../examples/cylinder_wake/figures/dmd_eigenvalues.png)

All eigenvalues lie on the dashed unit circle, so none of the modes noticeably grows or
decays: the wake has settled into a periodic state. The eigenvalue at $\lambda = 1$
does not oscillate; it represents the time-averaged wake, because the example does not
subtract the mean. The other 20 eigenvalues form
10 pairs, mirrored about the horizontal axis. Each pair is one real oscillation, and
its frequency follows from the angle of the eigenvalue: the pair closest to
$\lambda = 1$ is the vortex shedding at $f = 0.1654$ (in the simulation's time units),
and the other pairs are its harmonics $2f, 3f, \dots, 10f$.

The **shedding mode**, mode 10 in the example's run, is complex. Its real and imaginary
parts show the same vortex street at two moments a quarter of a period apart:

![DMD shedding mode of the cylinder wake](../examples/cylinder_wake/figures/dmd_mode_10.png)

Up to their signs, these two patterns resemble the first two [POD modes](pod.md#an-example-the-wake-behind-a-cylinder)
of the same flow.


## How DMD works

### A linear model of the dynamics

DMD looks for a matrix $A$ that advances every snapshot to the next one:

```math
x_{j+1} \approx A\,x_j ,
```

where $x_j$ is snapshot $j$, a column of the [snapshot matrix](pod.md#snapshots-and-the-snapshot-matrix).
On this page, snapshots are counted from $j = 0$, so that the first snapshot is $x_0$.
Each eigenvector of $A$ is a **DMD mode** $\phi_k$, and its eigenvalue $\lambda_k$ is a
complex number that states how the mode changes over one time step. The snapshots are
then approximated as

```math
x_j \approx \sum_{k=1}^{r} b_k\,\phi_k\,\lambda_k^{\,j}, \qquad j = 0, 1, \dots, n_t - 1,
```

where $b_k$ is the **amplitude** of mode $k$. Multiplying by $\lambda_k$ once per time
step turns the mode's phase by a fixed angle (an oscillation) and multiplies its size by
$\lvert\lambda_k\rvert$ (growth or decay).

Fluid flows are nonlinear, so a linear model is a strong assumption. It is nevertheless
often useful: for flows dominated by periodic behaviour, such as vortex shedding, DMD
modes frequently match the observed frequencies and structures.

### From eigenvalues to frequencies and growth rates

Think of a damped mass on a spring. After a push, it oscillates at a frequency $f$ while
its amplitude decays: its motion is proportional to $e^{g t}\cos(2\pi f t + \varphi)$,
with a negative growth rate $g$ and a phase $\varphi$. A DMD mode behaves in the same
way: it oscillates at a frequency $f$ and grows ($g > 0$) or decays ($g < 0$)
exponentially. In complex notation, its time
dependence is $e^{(g + 2\pi i f)\,t}$.

The snapshots are a time step $\Delta t$ apart, so from one snapshot to the next this
factor is multiplied by

```math
\lambda = e^{(g + 2\pi i f)\,\Delta t} = e^{g\,\Delta t}\; e^{2\pi i f\,\Delta t} .
```

This is the DMD eigenvalue. Written in polar form,
$\lambda = \lvert\lambda\rvert\,e^{i\theta}$, its magnitude and angle give the growth
rate and the frequency:

```math
g = \frac{\ln\lvert\lambda\rvert}{\Delta t}, \qquad f = \frac{\theta}{2\pi\,\Delta t} .
```

Here $\Delta t$ is the time step, the mean spacing of the time values (see
[Evenly spaced snapshots](preparing-your-data.md#evenly-spaced-snapshots)). In short:

- $\lvert\lambda\rvert < 1$: the mode **decays** ($g < 0$);
- $\lvert\lambda\rvert = 1$: the mode keeps a constant size ($g = 0$);
- $\lvert\lambda\rvert > 1$: the mode **grows** ($g > 0$);
- the angle $\theta$ is the phase advance per time step.

FluidModes reports $g$ in 1 per time unit and $f$ in cycles per time unit, which are
1/s and Hz if the time values are in seconds. Over a time interval $\tau$, a mode's size
changes by the factor $e^{g\tau}$. Equivalently, FluidModes computes the
*continuous-time eigenvalue* $\omega = g + 2\pi i f = (\ln\lambda)/\Delta t$.

The angle $\theta$ lies between $-\pi$ and $\pi$, so the frequencies lie between
$-1/(2\Delta t)$ and $1/(2\Delta t)$, the **Nyquist frequency**. Faster oscillations
cannot be resolved from the snapshots and appear at a lower, *aliased* frequency.

### Pairs of modes

FluidModes input is real, so every eigenvalue is either real or one of a
**complex-conjugate pair** $\lambda_k$, $\bar\lambda_k$. The two members of a pair have
frequencies $+f$ and $-f$, the same growth rate, and complex-conjugate modes and
amplitudes. Together they describe one real oscillation at frequency $\lvert f\rvert$,
which contributes

```math
2\,\operatorname{Re}\!\left(b_k\,\phi_k\,\lambda_k^{\,j}\right)
```

to snapshot $j$. A real positive eigenvalue describes a mode that does not oscillate
($f = 0$); without mean subtraction, the mean field typically appears as such a mode with
$\lambda$ close to 1. A real negative eigenvalue gives $f = 1/(2\Delta t)$: the mode
changes sign at every time step.

### How FluidModes computes the modes

FluidModes uses the *exact DMD* algorithm (Tu et al. 2014) as implemented in
[PyDMD](https://pydmd.github.io/PyDMD/):

1. The snapshots are split into $X_1$ (snapshots $0$ to $n_t - 2$) and $X_2$ (snapshots
   $1$ to $n_t - 1$), so that each column of $X_2$ is the snapshot after the
   corresponding column of $X_1$.
2. The singular value decomposition of $X_1$ is truncated to rank $r$ (see
   [Choosing the rank](#choosing-the-rank)).
3. The matrix $A$ that best maps $X_1$ to $X_2$, in the least-squares sense, is
   projected onto the $r$ leading left singular vectors of $X_1$ (its POD modes without
   mean subtraction). The eigenvalues of this $r \times r$ matrix are the DMD
   eigenvalues $\lambda_k$.
4. Its eigenvectors are mapped back to the full space; these are the DMD modes
   $\phi_k$.
5. The amplitudes $b_k$ are fitted, by least squares, to the **first snapshot** only.

This gives $r$ modes, at most $\min(n_\mathrm{dof}, n_t - 1)$. The modes are **not
normalized** to unit length; [Which modes are meaningful?](#which-modes-are-meaningful)
explains why this matters.


## Running DMD

```bash
fluidmodes dmd your_data.csv --output dmd_output
```

Here `your_data.csv` stands for your input file (see
[Preparing your data](preparing-your-data.md)). DMD needs at least two snapshots, evenly
spaced in time and in their correct order. The most useful options are:

| Option | Effect |
|--------|--------|
| `--rank R` | Truncate the SVD to rank `R`, giving `R` modes (between 1 and $\min(n_\mathrm{dof}, n_t - 1)$). Without it, no truncation is applied. |
| `--subtract-mean` | Model the fluctuations about the temporal mean instead of the full snapshots; read [Mean subtraction](#mean-subtraction) first. |
| `--plot-modes 1 2 …` | Plot the real and imaginary parts of the listed modes. |
| `--dt DT` | Time step between frames; required for PNG input. |
| `--grid-shape NY NX` | For a table with one field per row: the grid size, so that modes are plotted as images (see [Preparing your data](preparing-your-data.md#writing-the-table)). |
| `--output DIR` | Output directory, which must not exist yet (default: `dmd_output`). |
| `--figures DIR` | Directory for the plots (default: `figures/` in the output directory). It may already exist, so that several runs can share it; a run stops before the analysis if one of its plots is already there. |
| `--digits D` | Significant digits of the results in `eigenvalues.csv`, from 1 to 17 (default: 8). |

For example, for a sequence of PNG images with 5 modes, plotting two of them:

```bash
fluidmodes dmd frames/*.png --dt 0.001 --rank 5 --plot-modes 1 2 --output dmd_output
```

### Choosing the rank

`--rank R` keeps only the `R` most energetic directions of the data when fitting the
model, and DMD returns `R` modes.

- **Without `--rank`**, DMD returns $\min(n_\mathrm{dof}, n_t - 1)$ modes and fits the
  model to every direction of the data, also to those that hold only noise or, in clean
  data with few structures, only rounding errors. These directions produce spurious
  modes, which can even appear to grow. For example, 30 snapshots of two clean
  travelling waves at 50 points give 29 modes without `--rank`, some of them growing;
  with `--rank 4`, DMD finds exactly the two waves.
- **With `--rank`**, the directions with little energy are left out, and with them the
  spurious modes.

A good starting point is to run [POD](pod.md) with `--no-subtract-mean` (matching DMD's
default) and to choose the rank at which the energy spectrum has dropped to the noise
level. In rare cases, a direction without information gives an eigenvalue of exactly
zero, whose growth rate and frequency are undefined; FluidModes then stops with an error.
Set or reduce `--rank`, or check the input data.

### Mean subtraction

Mean subtraction is **off by default** for DMD. Without it, DMD models the full
snapshots, and the mean field typically appears as a non-oscillating mode with
$\lambda$ close to 1, as in the cylinder example.

`--subtract-mean` makes DMD model the fluctuations about the temporal mean. Use it with
care: if no truncation is applied and the first $n_t - 1$ fluctuation snapshots are
linearly independent, which is common when $n_\mathrm{dof} > n_t$, DMD returns
$n_t - 1$ eigenvalues exactly on the unit circle, at the frequencies

```math
f = \pm\frac{k}{n_t\,\Delta t}, \qquad k = 1, 2, \dots, \left\lfloor \frac{n_t - 1}{2} \right\rfloor ,
```

and, if $n_t$ is even, also at $f = 1/(2\Delta t)$. These are the frequencies of a
discrete Fourier transform of the record (Chen, Tu & Rowley 2012). They are fixed by
the record length rather than by the flow, and all growth rates are zero, whatever the
flow actually does.


## Reading the results

### Output files

All `.npy` files except `mean.npy` contain complex numbers.

| File | Contents |
|------|----------|
| `eigenvalues.csv` | One row per mode: eigenvalue, growth rate, frequency, and amplitude (columns below) |
| `eigenvalues.npy` | The eigenvalues $\lambda_k$ |
| `modes.npy` | The modes as columns of an array with $n_\mathrm{dof}$ rows; column `k − 1` is mode `k` |
| `amplitudes.npy` | The amplitudes $b_k$ |
| `dynamics.npy` | The time evolution $b_k \lambda_k^{\,j}$ of each mode: one row per mode, one column per snapshot |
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
  statistically steady or periodic state, the physically relevant modes are expected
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
an oscillating mode, they are two views of the same structure a quarter of a period
apart, as in the cylinder example above.

### Which modes are meaningful?

DMD returns as many modes as the rank, and not all of them describe the flow. The mode
numbers follow the order in which PyDMD returns the modes; mode 1 is *not necessarily*
the most important mode. Useful indicators, none of them conclusive on its own, are:

1. **Small growth rate:** for a statistically steady or periodic flow, the eigenvalue
   lies close to the unit circle.
2. **Large contribution:** the product $\lvert b_k\rvert\,\lVert\phi_k\rVert$ of the
   amplitude and the size of the mode is large compared with that of other modes. The
   amplitude alone is not enough, for two reasons: the modes are not normalized to unit
   length, and the amplitudes are fitted to the first snapshot, so a quickly decaying
   mode can have a large amplitude yet contribute little over the record.
3. **A smooth mode shape** that makes physical sense, rather than small-scale scatter.
4. **Robustness:** the frequency and the mode shape change little when `--rank` is
   changed or a different part of the record is analyzed.

An oscillating mode always comes with its conjugate partner, and the two count as one
physical structure. A mode with a real eigenvalue has no partner.

This snippet lists the six modes with the largest contribution to the first snapshot:

```python
import numpy as np

table = np.loadtxt("dmd_output/eigenvalues.csv", delimiter=",", skiprows=1, ndmin=2)
modes = np.load("dmd_output/modes.npy")

mode_number = table[:, 0].astype(int)
growth_rate = table[:, 3]
frequency = table[:, 4]
contribution = table[:, 5] * np.linalg.norm(modes, axis=0)   # |b_k| * ||phi_k||

for i in np.argsort(contribution)[::-1][:6]:
    print(f"mode {mode_number[i]}: f = {frequency[i]:.4g}, "
          f"growth rate = {growth_rate[i]:.4g}, contribution = {contribution[i]:.4g}")
```


## Good to know

- **Standing oscillations are not found.** An oscillation with a single fixed spatial
  pattern, such as a standing wave $\phi(x)\cos(2\pi f t)$, is invisible to standard DMD.
  All its snapshots are multiples of the same pattern, and a linear model that maps
  multiples of one pattern onto each other can only make it grow, decay, or flip its
  sign at every step, not oscillate. Travelling structures, such as the waves in the
  [first example](getting-started.md#a-first-example) or a vortex street, involve at
  least two patterns and are found. If a frequency you expect is missing, check the POD
  coefficients or an SPOD spectrum.
- **All columns count equally.** FluidModes neither rescales variables nor weights grid
  points by area or volume; see
  [Different variables, non-uniform grids, and masks](preparing-your-data.md#different-variables-non-uniform-grids-and-masks).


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
