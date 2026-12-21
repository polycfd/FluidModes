# 3. POD: proper orthogonal decomposition

POD answers the question: **which spatial patterns carry the most energy in my data?**
It describes the snapshots as a sum of fixed patterns, the modes, each with a strength
that changes in time (see [page 2](2_basics.md)), and it ranks the modes by their
energy. On [page 1](1_getting-started.md), POD found the two waves of the example as two
pairs of modes. This page explains how POD finds them, how to run it on your own data,
and how to read its results. (POD is closely related to principal component analysis,
PCA, in statistics.)


## POD in a nutshell

| | |
|---|---|
| **You provide** | A sequence of snapshots: velocity fields, pressure probes, images, … |
| **You get** | Spatial **modes** (patterns), their **temporal coefficients** (how strongly each pattern is present at each time), and their **energy fractions** (each mode's share of the energy) |
| **Use it to** | Find the dominant structures in a flow, see how many structures are needed to describe it, and compress or reconstruct the data |
| **Requirements** | Strictly increasing time values, which need not be evenly spaced; POD does not use the order of the snapshots |


## The first example, revisited

On page 1, POD gave modes 1 and 2 about 40 % of the energy each, and modes 3 and 4 about
10 % each. Here is where these numbers come from.

**Modes have unit length.** Each mode is a list of 64 numbers, one per probe, scaled so
that the sum of their squares is 1. A sine of amplitude $a$ has the mean square $a^2/2$
([page 2](2_basics.md#oscillations)), so a sine-shaped mode over 64 probes has
$64 \times a^2/2 = 1$, which gives $a = \sqrt{2/64} \approx 0.18$: the values in the mode
plots of page 1. A mode only gives the shape of a pattern; its size is carried by the
coefficient.

**Coefficients carry the strength.** The coefficients of modes 1 and 2 reach about
±5.7. A mode times its coefficient, $0.18 \times 5.7 \approx 1$, is one of the two
standing waves of amplitude 1 into which wave 1 splits
([page 2](2_basics.md#travelling-and-standing-waves)).

**Energy is the sum of the squared coefficients.** The energy of a mode is the sum, over
all 320 snapshots, of its squared coefficient. A coefficient that oscillates with the
amplitude $\sqrt{32} \approx 5.66$ has the mean square 16, so mode 1 has the energy
$320 \times 16 = 5120$ (FluidModes gives 5142, because of the noise). The total energy
of the fluctuations is 12 867: 10 240 for wave 1 ($64 \times 320 \times \tfrac{1}{2}$),
2560 for wave 2, and the noise adds 67. Mode 1 therefore has $5142 / 12\,867 = 40.0$ %
of the energy.

**The sign is arbitrary.** Multiplying a mode and its coefficient by $-1$ does not change
their product, so POD may return either sign, and your plots may look flipped.


## A real flow: the wake behind a cylinder

The [cylinder-wake example](../examples/cylinder_wake/) analyzes the vorticity field
behind a circular cylinder at Reynolds number 100, where vortices are shed alternately
from the top and bottom of the cylinder and travel downstream. Apart from the first
one, the figures below are drawn by FluidModes; the example's README gives the
commands. An independent calculation with NumPy gives the same energies and modes, up to
the sign of each mode, to within rounding errors.

First, **the data**. The figure below shows, from top to bottom, the first snapshot, the
mean of all 151 snapshots, and their difference, the fluctuation, which POD analyzes.
The flow goes from left to right, and the white disc on the left is the cylinder; the
axes count the grid points, along the flow ($x$) and across it ($y$, counted from the
top). Red and blue mark vorticity of opposite signs, that is, fluid that rotates in
opposite directions. Near the cylinder, the vorticity reaches about ±18; the colour
scale of the first two panels ends at ±4, so that the wake remains visible. The figure
is drawn by [a short script](figures/pod/make_figures.py).

![A snapshot, the mean, and the fluctuation of the vorticity behind the cylinder](figures/pod/cylinder_snapshot_mean_fluctuation.png)

In the snapshot, vortices of opposite sign lie alternately a little above and below the
centre line. The mean shows the two layers of opposite vorticity that leave the top and
the bottom of the cylinder. The fluctuation is what remains when the mean is removed.

The **energy spectrum** shows the energy fraction of each of the 151 modes, on a
logarithmic vertical axis:

![POD energy spectrum of the cylinder wake](../examples/cylinder_wake/figures/pod_energy.png)

Modes 1 and 2 together carry 81.5 % of the fluctuation energy, so the flow is dominated
by a single structure: the vortex street. The modes come in pairs of nearly equal energy
(41.4 % and 40.1 %, then 5.4 % and 5.3 %, …): the vortex street travels downstream, and
a travelling structure needs a pair of modes, just like the waves of the first example.
From mode 43 on, the energy fractions level off at about $10^{-13}$: the data were stored
with 6 significant digits, and these modes describe the resulting rounding errors, not
flow structures.

The **modes** show where each pattern is strong. The images have the same orientation as
the figure above. Red and blue mark regions where the mode has opposite signs; since the
sign of a mode is arbitrary, only the contrast matters:

![POD mode 1 of the cylinder wake](../examples/cylinder_wake/figures/pod_mode_1.png)
![POD mode 2 of the cylinder wake](../examples/cylinder_wake/figures/pod_mode_2.png)

Like the fluctuation, the modes are not pictures of the vortices: they are patterns of
the deviation from the mean. Modes 1 and 2 show a row of regions centred on the centre
line, alternately positive and negative along the flow, and the same above and below
it. Mode 2 is mode 1 shifted downstream by about a quarter of the
distance between two regions of the same sign: the same quarter-wavelength shift as in
the first example. With coefficients that oscillate a quarter period apart, the pair
makes this pattern travel downstream with the vortices.


## How POD works

### Snapshots and the snapshot matrix

Each snapshot is a list of $n_\mathrm{dof}$ numbers, one per degree of freedom: a grid
point, a probe, a pixel, or one velocity component at a grid point. FluidModes stores
the $n_t$ snapshots as the columns of the **snapshot matrix**

```math
X = \begin{bmatrix} x_1 & x_2 & \cdots & x_{n_t} \end{bmatrix},
```

so $X$ has $n_\mathrm{dof}$ rows and $n_t$ columns, and column $x_j$ is the snapshot at
time $t_j$.

### Mean subtraction

By default, FluidModes first subtracts the **temporal mean**

```math
\bar{x} = \frac{1}{n_t} \sum_{j=1}^{n_t} x_j
```

from every snapshot and analyzes the **fluctuations** $x'_j = x_j - \bar{x}$. The mean
field usually carries by far the largest part of the energy of the raw data. Without
mean subtraction, the first mode would approximate the mean field and dominate the energy
fractions, which would hide how the energy is shared among the fluctuating structures.
Use `--no-subtract-mean` only when you deliberately want to decompose the raw data, for
example to compare with a POD computed elsewhere without mean subtraction.

### Writing the snapshots as a sum of patterns

POD approximates every snapshot as a weighted sum of $r$ fixed spatial patterns
$\phi_1, \dots, \phi_r$, the **modes**:

```math
x'_j \approx a_1(t_j)\,\phi_1 + a_2(t_j)\,\phi_2 + \dots + a_r(t_j)\,\phi_r
= \sum_{k=1}^{r} a_k(t_j)\,\phi_k .
```

The modes do not change in time; only their weights, the **temporal coefficients**
$a_k(t_j)$, do. This is similar to a Fourier series, which writes a signal as a sum of
sines and cosines. The difference is that POD does not prescribe the patterns: it
derives them from the data.

POD chooses the modes so that, for every number of modes $r$, the approximation above
is as accurate as possible: no other set of $r$ spatial patterns gives a smaller mean
squared error over all snapshots. As a consequence:

- the modes are **orthonormal**: each has unit length (the squares of its values add up
  to 1), and any two different modes are perpendicular (the products of their values,
  point by point, add up to 0);
- the coefficients of different modes are **uncorrelated** over time (after mean
  subtraction): $\sum_j a_k(t_j)\,a_l(t_j) = 0$ for $k \neq l$;
- the modes are **ordered by energy**, from the largest to the smallest.

### Energy

The energy of the analyzed data is the sum of the squares of all its entries
([page 2](2_basics.md#energy)). The energy of mode $k$ is the sum over all snapshots of
its squared coefficient, $\sum_j a_k(t_j)^2$, and its **energy fraction** $e_k$ is that
energy divided by the total. Because the modes are orthonormal and the coefficients
uncorrelated, the energies of the modes add up to the total energy, and the energy
fractions of all modes add up to 1.

### How FluidModes computes the modes (optional)

*You do not need this section to use FluidModes.* FluidModes obtains the modes,
coefficients, and energies from the **singular value decomposition** (SVD), a standard
matrix factorization, of the analyzed matrix $X'$ (or $X$ without mean subtraction):

```math
X' = U \Sigma V^\top = \sigma_1 u_1 v_1^\top + \sigma_2 u_2 v_2^\top + \dots
```

The second form shows why the SVD is exactly what POD needs: it writes the data as a sum
of terms, each a fixed spatial pattern $u_k$ (a column of $U$) times a time history
$\sigma_k v_k$ (a column of $V$, scaled by $\sigma_k$), ordered from the largest term to
the smallest. With $m = \min(n_\mathrm{dof}, n_t)$, there are $m$ such terms, and the
**singular values** satisfy $\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_m \ge 0$. The
modes and coefficients are

```math
\phi_k = u_k, \qquad a_k(t_j) = \sigma_k V_{jk} ,
```

and the energy of mode $k$ and its energy fraction are

```math
\sum_{j=1}^{n_t} a_k(t_j)^2 = \sigma_k^2, \qquad
e_k = \frac{\sigma_k^2}{\sigma_1^2 + \sigma_2^2 + \dots + \sigma_m^2} .
```

The denominator always includes all $m$ singular values, also those of modes that were
not kept with `--rank`.


## Running POD

```bash
fluidmodes pod your_data.csv --output pod_output
```

Here `your_data.csv` stands for your input file; page 6,
[Preparing your data](6_preparing-your-data.md), shows how to write it. The options are:

| Option | Effect |
|--------|--------|
| `--rank R` | Keep only the `R` most energetic modes (between 1 and $\min(n_\mathrm{dof}, n_t)$). Without it, all modes are kept. |
| `--no-subtract-mean` | Analyze the raw snapshots instead of the fluctuations. |
| `--plot-modes 1 2 …` | Plot the listed modes. |
| `--plot-coefficients 1 2 …` | Plot the temporal coefficients of the listed modes. |
| `--dt DT` | Time step between frames; required for PNG input. |
| `--grid-shape NY NX` | The grid size of the fields in a table or NPZ file, so that modes are plotted as images (see [Preparing your data](6_preparing-your-data.md#fields-on-a-grid)); NPZ files of 2-D fields carry their grid. |
| `--output DIR` | Output directory, which must not exist yet (default: `pod_output`). |
| `--figures DIR` | Directory for the plots (default: `figures/` in the output directory). It may already exist, so that several runs can share it; a run stops before the analysis if one of its plots is already there. |
| `--digits D` | Significant digits of the results in the CSV files, from 1 to 17 (default: 8). |

For example, for a sequence of PNG images, keeping 5 modes and plotting three of them:

```bash
fluidmodes pod frames/*.png --dt 0.001 --rank 5 --plot-modes 1 2 3 --plot-coefficients 1 2 --output pod_output
```

Mode numbers count from 1: mode 1 is the mode with the largest energy.


## Reading the results

### Output files

| File | Contents |
|------|----------|
| `energy.csv` | Columns `mode`, `energy_fraction`; one row per kept mode |
| `singular_values.csv` | Columns `mode`, `singular_value`; one row per kept mode. The square of a singular value is the energy of its mode. |
| `modes.npy` | The modes as columns of an array with $n_\mathrm{dof}$ rows; column `k − 1` is mode `k` |
| `coefficients.csv` | Columns `time`, `a1`, `a2`, …; one row per snapshot |
| `mean.npy` | The temporal mean $\bar{x}$; only written when the mean was subtracted |
| `figures/pod_energy.png` | Energy fraction versus mode number, on a logarithmic axis |
| `figures/pod_mode_k.png` | Plot of mode `k`, for each `k` given to `--plot-modes` |
| `figures/pod_coefficient_k.png` | Plot of $a_k(t)$, for each `k` given to `--plot-coefficients` |

The CSV files give the results with 8 significant digits, or as many as `--digits`
sets; the `time` column of `coefficients.csv` repeats the input times with 15
significant digits. The `.npy` files hold the full precision.

### The energy spectrum

`figures/pod_energy.png` shows how quickly the energy decreases from mode to mode. The
energy axis is logarithmic, so that energies spanning many orders of magnitude remain
visible.

- **A few modes with most of the energy:** the flow is dominated by a few structures, as
  in the first example and the cylinder wake.
- **A slowly decreasing spectrum:** the energy is spread over many structures, as in
  turbulence with a wide range of scales, or measurement noise contributes much. Many
  modes are then needed to describe the data.
- **A sharp drop or a clear change of slope:** the modes beyond it usually contain only
  noise or small-scale structures, as modes 5 to 10 of the first example.

### Mode shapes and coefficients

A mode plot shows the pattern $\phi_k$: an image for PNG input, for NPZ files of 2-D
fields, and with `--grid-shape`, otherwise a line over the degree-of-freedom index (for a
table, its data columns, counted from 0). Images show positive values in red and
negative values in blue, on a colour scale symmetric about zero. Regions with large
positive or negative values are where the mode contributes most.

A coefficient plot shows $a_k(t)$, the strength of mode $k$ in each snapshot. A periodic
flow gives nearly sinusoidal coefficients, as in the first example; irregular
coefficients point to irregular or intermittent dynamics.

### Mode pairs

A travelling structure needs a pair of modes, as explained on
[page 2](2_basics.md#travelling-and-standing-waves). In POD, the two modes of a pair have
nearly equal energy, their patterns are shifted by a quarter wavelength, and their
coefficients oscillate at the same frequency, a quarter period apart. Together they
describe one travelling structure, and their combined energy is its energy. A standing
oscillation, such as $\sin(\kappa x)\cos(2\pi f t)$, needs only a single mode.

### The frequency of a coefficient

POD does not compute frequencies, but you can read the frequency of a periodic
coefficient from `coefficients.csv`. A *Fourier transform* splits a signal into
oscillations at the frequencies $0, 1/T_\mathrm{record}, 2/T_\mathrm{record}, \dots$ up
to the Nyquist frequency, for a record of length $T_\mathrm{record}$
([page 2](2_basics.md#sampling)), and gives how strongly each of them is present. This
snippet prints the strongest of them for mode 1; unlike POD itself, it needs evenly
spaced snapshots:

```python
import numpy as np

table = np.loadtxt("pod_output/coefficients.csv", delimiter=",", skiprows=1, ndmin=2)
time, a1 = table[:, 0], table[:, 1]            # time and coefficient of mode 1
dt = time[1] - time[0]                         # the snapshots are evenly spaced
power = np.abs(np.fft.rfft(a1)) ** 2           # how strongly each frequency is present
frequencies = np.fft.rfftfreq(a1.size, dt)     # 0, 1/T_record, 2/T_record, ...
strongest = np.argmax(power[1:]) + 1           # skip frequency 0, the mean of a1
print(f"mode 1 oscillates mainly at {frequencies[strongest]:.4g}, "
      f"resolution {frequencies[1]:.3g}")
```

For the first example, it gives 1 Hz, the frequency of wave 1, with a resolution of
0.05 Hz. For the cylinder wake, it gives 0.1656, with a resolution of 0.033: the
shedding frequency, which [DMD](4_dmd.md#a-real-flow-the-wake-behind-a-cylinder)
determines more precisely. The result is always one of the frequencies
$k/T_\mathrm{record}$, so it can be off by up to half the resolution.

### How many modes to keep

There is no universally correct number. Common choices are the smallest number of modes
that reaches a chosen share of the total energy (such as 90 %, 95 %, or 99 %, depending
on the purpose), or the number at which the energy spectrum levels off. To find the
smallest number of modes that reaches, for example, 95 %, run POD once without `--rank`
and add up the energy fractions:

```python
import numpy as np

energy = np.loadtxt("pod_output/energy.csv", delimiter=",", skiprows=1, ndmin=2)
cumulative = np.cumsum(energy[:, 1])        # cumulative[r - 1]: share of the first r modes
r = np.searchsorted(cumulative, 0.95) + 1   # smallest number of modes with at least 95 %
print(r)
```

For the first example, this gives 4: the two pairs of modes of the two waves.

### Reconstructing the data

The kept modes and coefficients approximate the analyzed data; adding the mean gives an
approximation of the original data:

```math
x_j \approx \bar{x} + \sum_{k=1}^{r} a_k(t_j)\,\phi_k .
```

In Python:

```python
import numpy as np

modes = np.load("pod_output/modes.npy")                                  # n_dof rows, r columns
table = np.loadtxt("pod_output/coefficients.csv", delimiter=",", skiprows=1, ndmin=2)
time = table[:, 0]
coefficients = table[:, 1:].T                                           # r rows, n_t columns

fluctuations = modes @ coefficients                                     # approximation of X'
mean = np.load("pod_output/mean.npy")                                   # only if the mean was subtracted
snapshots = fluctuations + mean[:, None]                                # approximation of X
```

With all modes kept, this reproduces the data up to the precision of
`coefficients.csv`: about 8 significant digits by default, and the full precision with
`--digits 17`.

For PNG input, each column of `modes.npy` is a flattened image. Restore the image with
`modes[:, k - 1].reshape(height, width)`, where `height` and `width` are the frame
dimensions in pixels; for NPZ fields of shape `(n_t, ny, nx)`, use `reshape(ny, nx)`, and
for a table read with `--grid-shape NY NX`, `reshape(NY, NX)`. For other fields on a grid
that you wrote to a table or an NPZ file, see
[Turning modes back into fields](6_preparing-your-data.md#turning-modes-back-into-fields).


## Good to know

- **The last mode can be empty.** After mean subtraction, $n_t$ snapshots span at most
  $n_t - 1$ independent patterns. When $n_t \le n_\mathrm{dof}$, the last mode
  therefore carries zero energy up to rounding errors. In `pod_energy.png` such modes lie
  below the axis, and the curve drops off its bottom edge; their values remain in
  `energy.csv`.
- **Truncated energy fractions do not add up to 1.** With `--rank`, the fractions of
  the kept modes add up to the share of the energy they capture together.
- **Large outputs.** Without `--rank`, `modes.npy` holds
  $n_\mathrm{dof} \times \min(n_\mathrm{dof}, n_t)$ numbers, which can be large for image
  sequences.
- **All columns count equally.** FluidModes neither rescales variables nor weights grid
  points by area or volume; see
  [Different variables, non-uniform grids, and masks](6_preparing-your-data.md#different-variables-non-uniform-grids-and-masks).


## Further reading

- Taira, K. et al. (2017). Modal analysis of fluid flows: An overview. *AIAA Journal*,
  55(12), 4013–4041. [doi:10.2514/1.J056060](https://doi.org/10.2514/1.J056060) — An
  accessible overview of POD, DMD, and related methods in fluid mechanics.
- Brunton, S. L. and Kutz, J. N. (2022). *Data-Driven Science and Engineering*, 2nd
  edition. Cambridge University Press.
  [doi:10.1017/9781009089517](https://doi.org/10.1017/9781009089517) — Covers the SVD,
  PCA, and POD with worked examples; the [companion website](https://databookuw.com)
  provides code and data.
- Holmes, P., Lumley, J. L. and Berkooz, G. (1996). *Turbulence, Coherent Structures,
  Dynamical Systems and Symmetry*. Cambridge University Press.
  [doi:10.1017/CBO9780511622700](https://doi.org/10.1017/CBO9780511622700) — The classic
  reference on POD in fluid mechanics.
- Lumley, J. L. (1967). The structure of inhomogeneous turbulent flows. In *Atmospheric
  Turbulence and Radio Wave Propagation* (eds. A. M. Yaglom and V. I. Tatarski),
  pp. 166–178. Nauka, Moscow (no DOI) — The paper that introduced POD to turbulence
  research.

**Next: [4. DMD](4_dmd.md)**
