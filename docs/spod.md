# Spectral Proper Orthogonal Decomposition (SPOD)

SPOD answers the question: **at each frequency, which spatial structures carry the most
energy in a statistically stationary flow?** It combines the energy ranking of
[POD](pod.md) with a decomposition into frequencies. If you are new to modal analysis,
read the POD page first.


## SPOD in a nutshell

| | |
|---|---|
| **You provide** | A long record of snapshots, evenly spaced in time, of a *statistically stationary* flow, whose statistics do not change over the record |
| **You get** | An **energy spectrum** (energy versus frequency for each mode) and, at every frequency, spatial **modes** ranked by energy |
| **Use it to** | Find the frequencies at which coherent structures are energetic, and see what these structures look like |
| **Keep in mind** | SPOD results are statistical averages; they need longer records than POD or DMD |


## An example: a turbulent jet

The [turbulent-jet example](../examples/turbulent_jet_spod/) analyzes the axisymmetric
($m = 0$) component of the pressure field of a turbulent jet at Mach 0.9, computed by
large-eddy simulation on a grid of 39 × 175 points (radial by axial). FluidModes
processes 5000 snapshots in blocks of 256 snapshots that overlap by half, which gives 38
blocks. The figures below are drawn by FluidModes; the example's README gives the
command. An independent calculation with NumPy gives the same eigenvalues and modes to
within rounding errors.

The **spectrum** shows the energy of the leading SPOD mode at every frequency:

![SPOD spectrum of the turbulent jet](../examples/turbulent_jet_spod/figures/spod_spectrum.png)

The spectrum peaks at $f = 0.234$ (in the simulation's time units). There, mode 1 carries
10.9 times the energy of mode 2 (columns `mode_1` and `mode_2` of `eigenvalues.csv`): at
these frequencies, a single structure dominates the jet. At high frequencies the modes
come closer together; at $f = 2.4$, mode 1 carries 1.4 times the energy of mode 2.

The **modes** show the shape of the leading structure at three frequencies. They are
*wavepackets*, trains of alternating positive and negative pressure along the jet, whose
wavelength shortens as the frequency increases:

![SPOD mode 1 of the turbulent jet at f = 0.176](../examples/turbulent_jet_spod/figures/spod_mode_1_frequency_1.png)
![SPOD mode 1 of the turbulent jet at f = 0.273](../examples/turbulent_jet_spod/figures/spod_mode_1_frequency_2.png)
![SPOD mode 1 of the turbulent jet at f = 0.371](../examples/turbulent_jet_spod/figures/spod_mode_1_frequency_3.png)


## How SPOD works

### Why another method?

POD ranks patterns by their energy over the whole record, but a single POD mode
generally mixes many frequencies. DMD gives modes with a single frequency each, but it
fits one linear model to one record, so its modes are not averages and can be sensitive
to noise in turbulent data.

SPOD is designed for **statistically stationary** flows. Such a flow is treated as a
random process: every stretch of the record is a sample of the same statistics. SPOD
uses many such samples to find, at each frequency, the structures that are on average
the most energetic. Each SPOD mode oscillates at a single frequency, and the modes at
one frequency are ranked by energy.

### The steps

FluidModes computes SPOD with [PySPOD](https://github.com/MathEXLab/PySPOD):

1. **Mean subtraction** (default): the temporal mean is removed from every degree of
   freedom.
2. **Blocks:** the record is split into blocks of $N_b$ consecutive snapshots, which may
   overlap. With 50 % overlap, each block starts halfway through the previous one:

   ```text
   record:   |-----------------------------------------------------|
   block 1:  |============|
   block 2:         |============|
   block 3:                |============|
                                    ...
   ```

3. **Fourier transform:** in every block, the time signal at each degree of freedom is
   split into sine and cosine waves of the resolved frequencies (a *Fourier transform*).
   Before that, the block is multiplied by a *Hamming window*, a smooth weighting that
   falls from about 1 in the middle of the block to 0.08 at its start and end. Without
   it, the abrupt cut at the block edges would let the energy of a frequency that lies
   between two resolved frequencies leak to frequencies far away, an effect called
   *spectral leakage*. The window keeps this leakage to the nearest few resolved
   frequencies, at the price of spreading each frequency over its immediate neighbours.
   The result is, for every block and every
   frequency, one complex spatial field: the amplitude and phase of that frequency at
   every point.
4. **POD at each frequency:** at each frequency, the fields from all $n_\mathrm{blocks}$
   blocks form an ensemble. SPOD finds the orthonormal spatial patterns that best
   represent this ensemble on average; these are the SPOD modes, and their energies are
   the SPOD **eigenvalues**. Each frequency has $n_\mathrm{blocks}$ modes, ranked from
   the largest eigenvalue to the smallest. At most $\min(n_\mathrm{blocks}, n_\mathrm{dof})$
   of them can carry energy, because the ensemble cannot contain more independent
   patterns than there are blocks or degrees of freedom.

Why blocks? A spectrum computed from a single stretch of turbulent data scatters
strongly from frequency to frequency. Averaging over many blocks reduces this scatter,
just as averaging repeated measurements reduces measurement noise.

Towne, Schmidt & Colonius (2018) showed that SPOD modes are optimally averaged DMD modes
from an ensemble of realizations of a stationary flow, and that they equal the modes of
*resolvent analysis* when the expansion coefficients of the resolvent modes are
uncorrelated. The method was first proposed by Lumley (1967).

### Blocks and overlap

The block size $N_b$ sets the **frequency resolution**

```math
\Delta f = \frac{1}{N_b\,\Delta t},
```

where $\Delta t$ is the time step. Consecutive blocks share
$n_\mathrm{overlap} = \lceil N_b \times \text{overlap} \rceil$ snapshots, where
$\lceil\cdot\rceil$ rounds up, and the record gives

```math
n_\mathrm{blocks} = \left\lfloor \frac{n_t - n_\mathrm{overlap}}{N_b - n_\mathrm{overlap}} \right\rfloor
```

blocks, where $\lfloor\cdot\rfloor$ rounds down. For example, 1000 snapshots with
$N_b = 100$ and overlap 0.5 give $n_\mathrm{overlap} = 50$ and
$n_\mathrm{blocks} = \lfloor 950/50 \rfloor = 19$.

The choice of $N_b$ is a trade-off:

- a **larger block** gives finer frequency resolution, but fewer blocks;
- **more blocks** give better converged statistics, because the eigenvalues are averages
  whose scatter decreases as the number of blocks grows.

More overlap gives more blocks from the same record, but because overlapping blocks
share data, the benefit of additional overlap diminishes. Schmidt & Colonius (2020)
discuss these choices in detail.

### Frequencies

Frequencies are in cycles per time unit, which is Hz if the time values are in seconds.
The resolved frequencies are

```math
f_k = k\,\Delta f, \qquad k = 0, 1, \dots, N_b/2 ,
```

that is $N_b/2 + 1$ frequencies, from zero to the Nyquist frequency $1/(2\Delta t)$.
FluidModes input is real, so only non-negative frequencies are reported. A physical
frequency between two resolved frequencies is not resolved exactly; its energy appears at
the neighbouring frequencies.


## Running SPOD

```bash
fluidmodes spod your_data.csv --block-size 100 --output spod_output
```

Here `your_data.csv` stands for your input file (see
[Preparing your data](preparing-your-data.md)). The snapshots must be evenly spaced in
time. The options are:

| Option | Effect |
|--------|--------|
| `--block-size NB` | Snapshots per block, $N_b$ (required). Must be even and at least 4. |
| `--overlap OV` | Fraction of each block shared with the next block, from 0 up to (but not including) 1 (default 0.5). |
| `--modes M` | Number of modes saved at every frequency (default 1). This affects only `modes.npy`, not the eigenvalues. |
| `--no-subtract-mean` | Analyze the raw snapshots instead of the fluctuations. |
| `--plot-frequency F` | Plot modes at the resolved frequency nearest to `F`; may be repeated. FluidModes prints the frequency it selected. |
| `--plot-modes 1 2 …` | Which saved modes to plot at each requested frequency (default: mode 1). Requires `--plot-frequency`. |
| `--dt DT` | Time step between frames; required for PNG input. |
| `--grid-shape NY NX` | For a table with one field per row: the grid size, so that modes are plotted as images (see [Preparing your data](preparing-your-data.md#writing-the-table)). |
| `--output DIR` | Output directory, which must not exist yet (default: `spod_output`). |
| `--figures DIR` | Directory for the plots (default: `figures/` in the output directory). It may already exist, so that several runs can share it; a run stops before the analysis if one of its plots is already there. |
| `--digits D` | Significant digits of the eigenvalues in `eigenvalues.csv`, from 1 to 17 (default: 8). |

For example, saving two modes per frequency and plotting both at the frequencies nearest
to 5 and 12:

```bash
fluidmodes spod your_data.csv --block-size 100 --modes 2 --plot-frequency 5 --plot-frequency 12 --plot-modes 1 2 --output spod_output
```

FluidModes checks that the settings make sense before running the SPOD calculation. It
requires

- an even block size with $4 \le N_b \le n_t$;
- an overlap that leaves at least one new snapshot per block,
  $n_\mathrm{overlap} \le N_b - 1$;
- at least two blocks;
- at most $\min(n_\mathrm{blocks}, n_\mathrm{dof})$ saved modes.

Odd block sizes are rejected because PySPOD scales their highest frequency incorrectly
(see [Eigenvalue scaling](#eigenvalue-scaling)). SPOD also needs at least two degrees of
freedom: for a table with a single data column, PySPOD stops with an error.


## Reading the results

### Output files

| File | Contents |
|------|----------|
| `eigenvalues.csv` | One row per frequency: column `frequency_cycles_per_input_time`, then the eigenvalues in columns `mode_1`, `mode_2`, … (there are as many modes as blocks) |
| `eigenvalues.npy` | The same eigenvalues; one row per frequency, column `k − 1` is mode `k` |
| `modes.npy` | The saved modes: one complex spatial field per frequency and saved mode, indexed as `[frequency, degree of freedom, mode]` |
| `mean.npy` | The temporal mean; only written when the mean was subtracted |
| `figures/spod_spectrum.png` | The mode-1 eigenvalue versus frequency; logarithmic axis when all values are positive |
| `figures/spod_mode_<m>_frequency_<i>.png` | Real and imaginary parts of saved mode `m` at the `i`-th requested `--plot-frequency` |

All eigenvalues are saved at every frequency, so the full energy distribution is
available even when only a few modes are saved. `eigenvalues.csv` gives the eigenvalues
with 8 significant digits, or as many as `--digits` sets, and the frequencies with 15;
the `.npy` files hold the full precision.

### The spectrum

- **Distinct peaks** mark frequencies at which a coherent structure is particularly
  energetic.
- **A smooth spectrum without peaks** indicates energy spread continuously over
  frequency, as in broadband turbulence.
- **A large gap between mode 1 and mode 2** at a frequency (columns 0 and 1 of
  `eigenvalues.npy`) means that a single structure carries most of the energy there, as
  around the peak of the jet spectrum above.

The Hamming window spreads the energy of each physical frequency over neighbouring
resolved frequencies, so two physical frequencies less than a few $\Delta f$ apart
cannot be clearly separated; increase `--block-size` for finer resolution. A ragged
spectrum that changes noticeably when a different part of the record is analyzed
indicates insufficient convergence; increase the number of blocks with a longer record,
a smaller block size, or more overlap. A smaller block size coarsens the frequency
resolution, so the two goals compete.

### Modes

The modes are complex. Each mode is determined only up to a complex phase factor:
multiplying it by $e^{i\theta}$ gives an equally valid mode. The real and imaginary parts
shown in a mode plot, one above the other for images wider than tall and otherwise side
by side, are therefore two views of the oscillating structure a quarter of a period
apart, not fixed physical quantities.

**Zero-energy modes.** If the data contain fewer independent structures at a frequency
than the number of saved modes, the extra modes carry no energy and have no defined
shape. FluidModes recognizes them by an eigenvalue at the level of rounding errors,

```math
\lambda_k \le \max(n_\mathrm{dof}, n_\mathrm{blocks})\,\varepsilon\,\lambda_1 ,
```

where $\varepsilon \approx 2.2 \times 10^{-16}$ is the machine precision and $\lambda_1$
is the mode-1 eigenvalue at the same frequency, or by a mode that PySPOD returns with
values that are not finite. It stores such modes as NaN in
`modes.npy`, reports for each mode at how many frequencies this happens, and refuses to
plot them; their eigenvalues are kept as computed. In measured or simulated turbulence,
noise and broadband content normally give every mode some energy; zero-energy modes
typically arise in noise-free synthetic data.

Loading the results in Python:

```python
import numpy as np

table = np.loadtxt("spod_output/eigenvalues.csv", delimiter=",", skiprows=1, ndmin=2)
frequencies = table[:, 0]
eigenvalues = np.load("spod_output/eigenvalues.npy")   # one row per frequency
modes = np.load("spod_output/modes.npy")               # [frequency, degree of freedom, mode]

leading = eigenvalues[:, 0]                            # mode-1 energy at each frequency
```


## Eigenvalue scaling

SPOD eigenvalues can be normalized in different ways, so values from different programs
are not directly comparable. FluidModes reports them as computed by PySPOD. In practice,
this means:

- **Units:** the eigenvalues have the units of the squared input data, for example
  m²/s² for velocities.
- **Coherent oscillations:** a structure $A\,\mathrm{Re}\{\phi\,e^{i(2\pi f t + \theta)}\}$
  with a unit-norm spatial pattern $\phi$, oscillating at a resolved frequency $f$
  between zero and the Nyquist frequency, gives an eigenvalue of $A^2/2$, its mean-square
  value, up to spectral leakage from other frequencies. This holds for a standing
  structure (a real $\phi$) and for a travelling one (a complex $\phi$); the
  [first example](getting-started.md#spod-which-structures-at-which-frequency) shows it
  for two travelling waves. At zero frequency (without mean subtraction) and at the
  Nyquist frequency, whose eigenvalues are not doubled (see below), the eigenvalue
  depends on the phase $\theta$; for a real $\phi$ it is $A^2\cos^2\theta$.
- **Sum:** the eigenvalues summed over all modes and frequencies are about $c$ times the
  time-averaged fluctuation energy, not equal to it. This energy is the temporal
  variance, summed over all degrees of freedom: the mean square of the fluctuations.
  (The [POD energy](pod.md#energy) is the sum of the same squares over all snapshots,
  $n_t$ times larger.) The factor $c$, given below, depends on the block size: 1.38 for
  $N_b = 64$, 1.37 for $N_b = 256$, and close to 1.36 for longer blocks.
- **Comparison with publications:** many publications, and the MATLAB code `spod.m` that
  accompanies Schmidt & Colonius (2020), report eigenvalues as **power spectral
  densities**: energy per unit frequency, in squared data units per frequency unit,
  whose sum over modes and frequencies times $\Delta f$ approximately equals the
  time-averaged fluctuation energy. To compare, convert a FluidModes eigenvalue
  $\lambda$ with $\lambda_\mathrm{PSD} = \lambda/(c\,\Delta f)$. The independent
  reference of the [turbulent-jet example](../examples/turbulent_jet_spod/) normalizes
  its Fourier transforms as given below, and agrees with FluidModes to within rounding
  errors.
- **Odd block sizes** are rejected, because PySPOD scales their highest frequency
  incorrectly (see below).

### The formulas

**Fourier coefficients.** For block $b$, the Fourier coefficient at the resolved
frequency $f_k$ is

```math
\hat{q}_b(f_k) = \frac{\sum_{j=0}^{N_b-1} w_j\, q_b(t_j)\, e^{-2\pi i jk/N_b}}{\sum_{j=0}^{N_b-1} w_j},
```

where $q_b(t_j)$ is the $j$-th snapshot of the block (by default, the fluctuation about
the temporal mean) and

```math
w_j = 0.54 - 0.46 \cos\!\left(\frac{2\pi j}{N_b - 1}\right)
```

is the Hamming window. Dividing by $\sum_j w_j$ compensates for the window's reduction
of oscillation amplitudes.

**Eigenvalues.** The eigenvalues at $f_k$ are those of the cross-spectral density matrix

```math
S(f_k) = \frac{1}{n_\mathrm{blocks}} \sum_{b=1}^{n_\mathrm{blocks}} \hat{q}_b(f_k)\, \hat{q}_b(f_k)^{\mathsf{H}},
```

where the superscript $\mathsf{H}$ denotes the conjugate transpose and all degrees of
freedom are weighted equally. Because only non-negative frequencies are reported, the
eigenvalues are doubled to include the energy at the corresponding negative frequency,
except at zero and the Nyquist frequency, which have no separate negative counterpart.

**Broadband content.** For energy spread smoothly over frequency, an eigenvalue equals
the corresponding power-spectral-density eigenvalue times the *equivalent noise
bandwidth* of the window, $c\,\Delta f$, with

```math
c = \frac{N_b \sum_j w_j^2}{\left(\sum_j w_j\right)^2} .
```

For the Hamming window, $c$ is 1.38 for $N_b = 64$, 1.37 for $N_b = 256$, and tends to
1.36 for long blocks. This factor is also why the eigenvalues sum to about $c$ times the
time-averaged fluctuation energy.

**Exact conversion to power spectral densities.**

```math
\lambda_\mathrm{PSD} = \lambda\,\Delta t\,\frac{\left(\sum_j w_j\right)^2}{\sum_j w_j^2} = \frac{\lambda}{c\,\Delta f} .
```

**Odd block sizes.** PySPOD 2.0 never doubles the eigenvalues at the highest resolved
frequency. For an even block size, that frequency is the Nyquist frequency and must not
be doubled. For an odd block size, it lies below the Nyquist frequency and does have a
negative counterpart, so its eigenvalues would be about half their correctly scaled
value. FluidModes therefore rejects odd block sizes.


## Good to know

- **Mean subtraction:** SPOD subtracts the temporal mean by default. Without it
  (`--no-subtract-mean`), the mean field adds a large contribution at and, through the
  window, near zero frequency.
- **Rounding of the overlap:** FluidModes computes $n_\mathrm{overlap}$ exactly as PySPOD
  does, with floating-point arithmetic. For some settings this rounds up to one more
  shared snapshot than the formula above gives by hand; for example, $N_b = 20$ with
  overlap 0.55 shares 12 snapshots, not 11. FluidModes reports the resulting number of
  blocks.
- **All columns count equally:** FluidModes neither rescales variables nor weights grid
  points by area or volume; see
  [Different variables, non-uniform grids, and masks](preparing-your-data.md#different-variables-non-uniform-grids-and-masks).


## Further reading

- Towne, A., Schmidt, O. T. and Colonius, T. (2018). Spectral proper orthogonal
  decomposition and its relationship to dynamic mode decomposition and resolvent
  analysis. *Journal of Fluid Mechanics*, 847, 821–867.
  [doi:10.1017/jfm.2018.283](https://doi.org/10.1017/jfm.2018.283) — The modern
  formulation of SPOD and its relation to DMD and resolvent analysis.
- Schmidt, O. T. and Colonius, T. (2020). Guide to spectral proper orthogonal
  decomposition. *AIAA Journal*, 58(3), 1023–1033.
  [doi:10.2514/1.J058809](https://doi.org/10.2514/1.J058809) — Practical guidance on
  computing SPOD and choosing its parameters.
- Welch, P. D. (1967). The use of fast Fourier transform for the estimation of power
  spectra: A method based on time averaging over short, modified periodograms. *IEEE
  Transactions on Audio and Electroacoustics*, 15(2), 70–73.
  [doi:10.1109/TAU.1967.1161901](https://doi.org/10.1109/TAU.1967.1161901) — The
  block-averaging method on which the SPOD estimate is based.
- Lumley, J. L. (1967). The structure of inhomogeneous turbulent flows. In *Atmospheric
  Turbulence and Radio Wave Propagation* (eds. A. M. Yaglom and V. I. Tatarski),
  pp. 166–178. Nauka, Moscow.
- [PySPOD](https://github.com/MathEXLab/PySPOD) — The library FluidModes uses to compute
  SPOD; its documentation is at
  [mathexlab.github.io/PySPOD](https://mathexlab.github.io/PySPOD/).
