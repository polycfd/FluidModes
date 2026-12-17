# Proper Orthogonal Decomposition (POD)

POD answers a simple question: **which spatial patterns appear most strongly in your
data?** It breaks a sequence of flow snapshots into a small number of patterns, called
*modes*, ranks them by how much they contribute, and tells you how strongly each pattern
is present in every snapshot.

POD is closely related to principal component analysis (PCA) in statistics.


## POD in a nutshell

| | |
|---|---|
| **You provide** | A sequence of snapshots: velocity fields, pressure probes, images, … |
| **You get** | Spatial **modes** (patterns), their **temporal coefficients** (how strongly each pattern is present at each time), and their **energy fractions** (how much each pattern contributes) |
| **Use it to** | Find the dominant structures in a flow, see how many structures are needed to describe it, and compress or reconstruct the data |
| **Requirements** | Strictly increasing time values, which need not be evenly spaced; the modes and energies do not depend on the order of the snapshots |


## An example: the wake behind a cylinder

The [cylinder-wake example](../examples/cylinder_wake/) analyzes the vorticity field
behind a circular cylinder at Reynolds number 100, where vortices are shed alternately
from the top and bottom of the cylinder. The figures below are drawn by FluidModes; the
example's README gives the commands. An independent calculation with NumPy gives the
same energies and, up to the arbitrary sign of each mode, the same modes, to within
rounding errors.

The **energy spectrum** shows the energy fraction of each mode:

![POD energy spectrum of the cylinder wake](../examples/cylinder_wake/figures/pod_energy.png)

Modes 1 and 2 together carry 81.5 % of the fluctuation energy, so the flow is dominated
by a single structure: the vortex street. The modes come in pairs of nearly equal energy
(41.4 % and 40.1 %, then 5.4 % and 5.3 %, …). Pairs like these are typical of travelling
structures, as explained [below](#mode-pairs). From mode 43 on, the energy fractions
level off at about $10^{-13}$: this is the noise level of the simulation data, and these
modes describe noise, not flow structures.

The **modes** themselves show where each pattern is strong. Red and blue mark vorticity
of opposite sign:

![POD mode 1 of the cylinder wake](../examples/cylinder_wake/figures/pod_mode_1.png)
![POD mode 2 of the cylinder wake](../examples/cylinder_wake/figures/pod_mode_2.png)

Modes 1 and 2 show the large alternating vortices of the wake, shifted downstream
relative to each other.


## How POD works

### Snapshots and the snapshot matrix

Each snapshot is a list of $n_\mathrm{dof}$ numbers, one per *degree of freedom*: a grid
point, a probe, a pixel, or one velocity component at a grid point. FluidModes stores
the $n_t$ snapshots as the columns of the **snapshot matrix**

```math
X = \begin{bmatrix} x_1 & x_2 & \cdots & x_{n_t} \end{bmatrix},
```

so $X$ has $n_\mathrm{dof}$ rows and $n_t$ columns, and column $x_j$ is the snapshot at
time $t_j$.

By default, FluidModes first subtracts the **temporal mean**

```math
\bar{x} = \frac{1}{n_t} \sum_{j=1}^{n_t} x_j
```

from every snapshot and analyzes the **fluctuations** $x'_j = x_j - \bar{x}$. The
reason is given in [Mean subtraction](#mean-subtraction).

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

- the modes are **orthonormal**: each has unit length, and different modes are
  perpendicular to each other;
- the temporal coefficients of different modes are **orthogonal in time**,
  $\sum_j a_k(t_j)\,a_l(t_j) = 0$ for $k \neq l$; after mean subtraction this means
  that they are uncorrelated;
- the modes are **ordered by energy**, from the largest to the smallest.

### Energy

The **energy** of the analyzed data is the sum of the squares of all its entries. The
energy of mode $k$ is the sum over all snapshots of its squared coefficient,
$\sum_j a_k(t_j)^2$, and the **energy fraction** $e_k$ is that energy divided by the
total. The energy fractions of all modes add up to 1.

If the data are velocity components on a uniform grid, this energy is proportional to
the kinetic energy, summed over all points and snapshots. After mean subtraction, $e_k$
is the fraction of the total variance of the data that mode $k$ captures.

### How FluidModes computes the modes

FluidModes obtains the modes, coefficients, and energies from the **singular value
decomposition** (SVD), a standard matrix factorization, of the analyzed matrix $X'$ (or
$X$ without mean subtraction):

```math
X' = U \Sigma V^\top .
```

With $m = \min(n_\mathrm{dof}, n_t)$, the matrix $U$ has $m$ orthonormal columns, the
POD modes; $\Sigma$ is a diagonal matrix of **singular values**
$\sigma_1 \ge \sigma_2 \ge \dots \ge \sigma_m \ge 0$; and $V$ has $m$ orthonormal
columns that describe the time dependence. The modes and coefficients are

```math
\phi_k = k\text{-th column of } U, \qquad a_k(t_j) = \sigma_k V_{jk} ,
```

and the energy of mode $k$ and its energy fraction are

```math
\sum_{j=1}^{n_t} a_k(t_j)^2 = \sigma_k^2, \qquad
e_k = \frac{\sigma_k^2}{\sigma_1^2 + \sigma_2^2 + \dots + \sigma_m^2} .
```

The denominator always includes all $m$ singular values, also those of modes that were
not retained with `--rank`.


## Running POD

```bash
fluidmodes pod your_data.csv --output pod_output
```

Here `your_data.csv` stands for your input file (see
[Preparing your data](preparing-your-data.md)). The most useful options are:

| Option | Effect |
|--------|--------|
| `--rank R` | Keep only the `R` most energetic modes (between 1 and $\min(n_\mathrm{dof}, n_t)$). Without it, all modes are kept. |
| `--no-subtract-mean` | Analyze the raw snapshots instead of the fluctuations. |
| `--plot-modes 1 2 …` | Plot the listed modes. |
| `--plot-coefficients 1 2 …` | Plot the temporal coefficients of the listed modes. |
| `--dt DT` | Time step between frames; required for PNG input. |
| `--grid-shape NY NX` | For a table with one field per row: the grid size, so that modes are plotted as images (see [Preparing your data](preparing-your-data.md#writing-the-table)). |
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
| `singular_values.csv` | Columns `mode`, `singular_value`; one row per kept mode |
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

- **A few modes with most of the energy:** the flow is dominated by a few coherent
  structures, as in the cylinder wake above.
- **A slowly decreasing spectrum:** the energy is spread over many structures, as in
  broadband turbulence, or measurement noise contributes significantly. Many modes are
  then needed to describe the data.
- **A clear change of slope:** often used to decide how many modes to keep; the modes
  beyond it usually contain small-scale structures or noise.

### Mode shapes and coefficients

A mode plot shows the pattern $\phi_k$: an image for PNG input and for tables read with
`--grid-shape`, otherwise a line over the column index. Images show positive values in
red and negative values in blue, on a colour scale symmetric about zero. Regions with
large positive or negative values are where the mode contributes most. A coefficient plot shows $a_k(t)$, the weight of mode $k$ in
each snapshot: a periodic flow gives nearly sinusoidal coefficients, and irregular
coefficients point to irregular or intermittent dynamics.

The **sign** of a mode is arbitrary: flipping the signs of $\phi_k$ and $a_k(t)$
together gives the same decomposition.

### Mode pairs

A travelling structure cannot be described by one fixed pattern whose strength changes
in time. A simple travelling wave shows why. With a wavenumber $\kappa$ and a frequency
$f$, a trigonometric identity splits it into two fixed patterns:

```math
\sin(\kappa x - 2\pi f t) = \sin(\kappa x)\,\cos(2\pi f t) - \cos(\kappa x)\,\sin(2\pi f t) .
```

The wave is the sum of the pattern $\sin(\kappa x)$ with the coefficient
$\cos(2\pi f t)$ and the pattern $\cos(\kappa x)$ with the coefficient
$-\sin(2\pi f t)$. POD therefore describes it with a **pair** of modes of nearly equal
energy:
the patterns are shifted by a quarter wavelength, and the coefficients oscillate at the
same frequency, a quarter period apart. Together, the two modes describe one travelling
structure, and their combined energy is its energy. The
[first example](getting-started.md#a-first-example) shows such pairs, and the vortex
street of the cylinder wake behaves in the same way.

A **standing** oscillation, such as $\sin(\kappa x)\cos(2\pi f t)$, is a single fixed
pattern whose strength changes in time, so POD describes it with a single mode.

### How many modes to keep

There is no universally correct number. Common choices are the smallest number of modes
that reaches a chosen fraction of the total energy (such as 90 %, 95 %, or 99 %,
depending on the purpose), or the number at which the energy spectrum levels off. To see
the cumulative energy, run POD once without `--rank` and add up the energy fractions:

```python
import numpy as np

energy = np.loadtxt("pod_output/energy.csv", delimiter=",", skiprows=1, ndmin=2)
cumulative = np.cumsum(energy[:, 1])   # cumulative[r - 1]: energy fraction of the first r modes
```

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
dimensions in pixels; for a table read with `--grid-shape NY NX`, use
`reshape(NY, NX)`. For other fields on a grid that you wrote to a table, see
[Turning modes back into fields](preparing-your-data.md#turning-modes-back-into-fields).


## Mean subtraction

The mean field usually carries by far the largest part of the energy of the raw data.
Without mean subtraction, the first mode typically approximates the shape of the mean
field and dominates the energy fractions, which hides how the energy is distributed
among the fluctuating structures. This is why FluidModes subtracts the mean by default.
Use `--no-subtract-mean` when you deliberately want to decompose the raw data, for
example to compare with a POD computed elsewhere without mean subtraction.


## Good to know

- **The last mode can be empty.** After mean subtraction, $n_t$ snapshots span at most
  $n_t - 1$ independent directions. When $n_t \le n_\mathrm{dof}$, the last mode
  therefore carries zero energy up to rounding errors. In `pod_energy.png` such modes lie
  below the axis, and the curve drops off its bottom edge; their values remain in
  `energy.csv`.
- **Truncated energy fractions do not add up to 1.** With `--rank`, the fractions of
  the kept modes add up to the energy fraction they capture together.
- **Large outputs.** Without `--rank`, `modes.npy` holds
  $n_\mathrm{dof} \times \min(n_\mathrm{dof}, n_t)$ numbers, which can be large for image
  sequences.
- **All columns count equally.** FluidModes neither rescales variables nor weights grid
  points by area or volume; see
  [Different variables, non-uniform grids, and masks](preparing-your-data.md#different-variables-non-uniform-grids-and-masks).


## Further reading

- Taira, K. et al. (2017). Modal analysis of fluid flows: An overview. *AIAA Journal*,
  55(12), 4013–4041. [doi:10.2514/1.J056060](https://doi.org/10.2514/1.J056060) — An
  accessible overview of POD, DMD, and related methods in fluid mechanics.
- Brunton, S. L. and Kutz, J. N. *Data-Driven Science and Engineering*, Cambridge
  University Press. The [companion website](https://databookuw.com) provides code and
  data. Covers the SVD, PCA, and POD with worked examples.
- Holmes, P., Lumley, J. L. and Berkooz, G. (1996). *Turbulence, Coherent Structures,
  Dynamical Systems and Symmetry*, Cambridge University Press — The classic reference on
  POD in fluid mechanics.
- Lumley, J. L. (1967). The structure of inhomogeneous turbulent flows. In *Atmospheric
  Turbulence and Radio Wave Propagation* (eds. A. M. Yaglom and V. I. Tatarski),
  pp. 166–178. Nauka, Moscow — The paper that introduced POD to turbulence research.
