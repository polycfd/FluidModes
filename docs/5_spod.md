# 5. SPOD: spectral proper orthogonal decomposition

SPOD answers the question: **at each frequency, which spatial patterns carry the most
energy in a statistically stationary flow**, that is, a flow whose statistics do not
change over the record? It combines the strengths of the two previous methods. A
[POD](3_pod.md) mode is ranked by its energy, but it generally mixes many frequencies.
A [DMD](4_dmd.md) mode has a single frequency, but DMD fits one model to the whole
record, so in turbulent or noisy data its modes are not averages and can be sensitive to
the noise. SPOD ranks its modes by energy, like POD, gives each of them a single
frequency, like DMD, and averages over many pieces of the record. On
[page 1](1_getting-started.md), SPOD found the energies of the two waves of the example
at their frequencies. This page explains how SPOD works, how to run it on your own data,
and how to read its results.


## SPOD in a nutshell

| | |
|---|---|
| **You provide** | A long record of snapshots, evenly spaced in time, of a statistically stationary flow |
| **You get** | An **energy spectrum** (the energy of each mode against frequency) and, at every frequency, spatial **modes** ranked by energy |
| **Use it to** | Find the frequencies at which coherent structures are energetic, and see what these structures look like |
| **Keep in mind** | SPOD results are averages over many pieces of the record, so SPOD needs longer records than POD or DMD |


## The first example, revisited

On page 1, SPOD was run with blocks of 64 snapshots and found energy peaks of 32 at 1 Hz
and 8 at 2.5 Hz. Here is what it did.

**Blocks.** SPOD cut the 320 snapshots into pieces of 64 snapshots, that is 4 seconds,
called **blocks**. By default, each block starts halfway through the previous one, at
snapshots 0, 32, 64, …, 256: 9 blocks.

**Frequencies.** In each block, SPOD split the signal of every probe into oscillations at
the frequencies that fit a whole number of cycles into the 4-second block: 0, 0.25, 0.5,
…, up to the Nyquist frequency of 8 Hz ([page 2](2_basics.md#sampling)). That makes 33
frequencies, 0.25 Hz apart, and 1 Hz and 2.5 Hz are among them.

**Energy at each frequency.** At each frequency, SPOD collected what the 9 blocks contain
at that frequency and found the patterns that carry the most energy on average: the
SPOD modes. Their energies are called the **SPOD eigenvalues**, because SPOD computes
them as the eigenvalues of a matrix; they are energies, not related to the eigenvalues of
DMD. There are as many modes at each frequency as blocks, here 9, ranked by energy; each
of them is found from all 9 blocks together, not from a single block. The *leading*
eigenvalue is that of mode 1. It is the time-averaged energy
([page 2](2_basics.md#energy)): 32 for wave 1 and 8 for wave 2. At these two
frequencies, mode 2 carries only about 0.001, the level of the noise: a single
structure, the wave, holds the energy there.

**The values next to the peaks.** Before splitting a block into frequencies, SPOD
multiplies it by a smooth weighting, a **window**, for the reason explained under
[The steps](#the-steps). The window makes each wave also appear, about a fifth as
strong, at the neighbouring frequencies: 6.1 beside the peak of 32, and 1.5 beside the
peak of 8. The peaks themselves keep the full energy of the waves, so a peak and its two
neighbours together add up to more than the energy of the wave: $32 + 6.1 + 6.1 = 44$,
about 1.4 times 32 (see [Eigenvalue scaling](#eigenvalue-scaling)). Away from
the waves, the spectrum lies at about 0.001: the noise.

**The modes.** SPOD modes are complex, so their plots show a real and an imaginary
part, two snapshots of the wave a quarter period apart
([page 2](2_basics.md#oscillations-as-complex-numbers)). Their values, about ±0.125, are
smaller than POD's ±0.18, because the real and imaginary parts share the unit length:
the 64 complex values each have a size of about $1/8 = 0.125$, and
$64 \times 0.125^2 = 1$. The plots are numbered in the order of the requested
frequencies: `spod_mode_1_frequency_1.png` is mode 1 at the first frequency given with
`--plot-frequency`.


## A real flow: a turbulent jet

The [turbulent-jet example](../examples/turbulent_jet_spod/) analyzes the pressure of a
turbulent jet at Mach 0.9, computed by large-eddy simulation (a simulation that resolves
the large turbulent eddies). It uses the part of the pressure that is the same at every
angle around the jet axis (the azimuthal wavenumber $m = 0$), on a grid of 39 × 175
points (radial by axial). FluidModes processes 5000 snapshots in blocks of 256 snapshots
that overlap by half, which gives 38 blocks. The figures below are drawn by FluidModes;
the example's README gives the command. An independent calculation with NumPy gives the
same eigenvalues and modes to within rounding errors.

The **spectrum** shows the leading eigenvalue at every frequency, on a logarithmic
vertical axis:

![SPOD spectrum of the turbulent jet](../examples/turbulent_jet_spod/figures/spod_spectrum.png)

Unlike the clean waves of the first example, the turbulent jet has energy at all
frequencies, with a broad peak at $f = 0.234$ (in the simulation's time units). There,
mode 1 carries 10.9 times the energy of mode 2 (columns `mode_1` and `mode_2` of
`eigenvalues.csv`, plotted under [The spectrum](#the-spectrum)): at these frequencies, a
single structure dominates the jet. At high
frequencies the modes come closer together; at $f = 2.4$, mode 1 carries 1.4 times the
energy of mode 2.

The **modes** show the leading structure at three frequencies around the peak, the
frequencies plotted in the example of the original SPOD code. In these images, the jet
flows from left to right, the jet axis is the bottom row, and the outer edge of the grid
is the top row. The axes count grid points, which are closer together near the nozzle
and the axis than further out, so the images are distorted. Red and blue mark opposite
signs, and the real and imaginary parts are two snapshots a quarter period apart:

![SPOD mode 1 of the turbulent jet at f = 0.176](../examples/turbulent_jet_spod/figures/spod_mode_1_frequency_1.png)
![SPOD mode 1 of the turbulent jet at f = 0.273](../examples/turbulent_jet_spod/figures/spod_mode_1_frequency_2.png)
![SPOD mode 1 of the turbulent jet at f = 0.371](../examples/turbulent_jet_spod/figures/spod_mode_1_frequency_3.png)

The modes are *wavepackets*: trains of alternating positive and negative pressure that
travel along the jet, whose wavelength shortens as the frequency increases. That they
travel downstream can be read from the plots: the imaginary part, the structure a
quarter period earlier ([page 2](2_basics.md#oscillations-as-complex-numbers)), is the
real part shifted upstream.


## How SPOD works

SPOD is designed for **statistically stationary** flows. In such a flow, every stretch
of the record is a sample of the same statistics. SPOD uses many such samples, the
blocks, to find at each frequency the patterns that are on average the most energetic.
In a turbulent flow, the strength and phase of a structure at a given frequency change
from block to block; the wavepackets of the jet, for example, come and go. An SPOD mode
therefore has no time history, unlike a POD or DMD mode: SPOD gives no coefficients,
and its eigenvalue is the average energy of the mode. A spectrum computed from a single
stretch of turbulent data scatters strongly from frequency to frequency, typically by
about as much as its own value. Averaging over $K$ independent blocks reduces this
scatter to about $1/\sqrt{K}$ of the value, just as averaging repeated measurements
reduces measurement noise ([Harris 1978](https://doi.org/10.1109/PROC.1978.10837)): to
about 30 % for 10 blocks and about 20 % for 30.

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

3. **Fourier transform:** in every block, the signal at each degree of freedom is
   split into oscillations at the frequencies that fit a whole number of cycles into
   the block (a *Fourier transform*). Before that, the block is multiplied by a
   *Hamming window*, a smooth weighting that falls from about 1 in the middle of the
   block to 0.08 at its start and end. Without it, the abrupt cut at the block edges
   would let the energy of a frequency that lies between two of these frequencies leak
   to frequencies far away, an effect called *spectral leakage*. The window keeps this
   leakage to the nearest few frequencies, at the price of spreading each frequency over
   its immediate neighbours. The result is, for every block and every frequency, one
   complex spatial field: the amplitude and phase of that frequency at every point.
4. **POD at each frequency:** at each frequency, the fields from all $n_\mathrm{blocks}$
   blocks form a collection. SPOD finds the spatial patterns that best represent this
   collection on average, as POD does for snapshots: these are the SPOD modes, and their
   energies are the SPOD eigenvalues. Each frequency has $n_\mathrm{blocks}$ modes,
   ranked from the largest eigenvalue to the smallest. At most
   $\min(n_\mathrm{blocks}, n_\mathrm{dof})$ of them can carry energy, because the
   collection cannot contain more independent patterns than there are blocks or degrees
   of freedom.

The method goes back to Lumley (1967); [Towne, Schmidt & Colonius (2018)](https://doi.org/10.1017/jfm.2018.283) describe its
modern form and its relation to DMD.

### Blocks, overlap, and frequencies

The block size $N_b$ sets the **frequency resolution**, the spacing of the frequencies,

```math
\Delta f = \frac{1}{N_b\,\Delta t},
```

where $\Delta t$ is the time step: one over the duration of a block, as for a whole
record on [page 2](2_basics.md#sampling). The frequencies are

```math
f_k = k\,\Delta f, \qquad k = 0, 1, \dots, N_b/2 ,
```

that is $N_b/2 + 1$ frequencies, from zero to the Nyquist frequency $1/(2\Delta t)$.
Frequencies are in cycles per time unit, which is Hz if the time values are in seconds.
FluidModes input is real, so only non-negative frequencies are reported
([page 2](2_basics.md#oscillations-as-complex-numbers)). A physical frequency between two
resolved frequencies is not resolved exactly; its energy appears at the neighbouring
frequencies, and the peak is lower than its energy, down to about two thirds halfway
between them (the *scalloping loss* of the window;
[Harris 1978](https://doi.org/10.1109/PROC.1978.10837)).

Consecutive blocks share $n_\mathrm{overlap} = \lceil N_b \times \text{overlap} \rceil$
snapshots, where $\lceil\cdot\rceil$ rounds up, and the record gives

```math
n_\mathrm{blocks} = \left\lfloor \frac{n_t - n_\mathrm{overlap}}{N_b - n_\mathrm{overlap}} \right\rfloor
```

blocks, where $\lfloor\cdot\rfloor$ rounds down. For example, the first example's 320
snapshots with $N_b = 64$ and overlap 0.5 give $n_\mathrm{overlap} = 32$ and
$n_\mathrm{blocks} = \lfloor 288/32 \rfloor = 9$.

### Choosing the block size

The block size is the most important choice in SPOD, and it is a trade-off: a larger
block gives finer frequency resolution, but fewer blocks to average over. A starting
point:

1. **Resolution:** choose $N_b$ so that the frequencies you want to tell apart are more
   than 2 steps of $\Delta f = 1/(N_b\,\Delta t)$ apart. The window spreads each
   frequency over its neighbours, and two oscillations of equal strength that are closer
   than 1.8 $\Delta f$, the 6-dB bandwidth of the Hamming window, merge into a single
   peak ([Harris 1978](https://doi.org/10.1109/PROC.1978.10837)). A weak oscillation next
   to a strong one needs more distance. In the first example, the waves at 1 Hz and
   2.5 Hz are 6 steps of 0.25 Hz apart.
2. **Number of blocks:** with the default overlap of one half, the formula above gives
   $n_\mathrm{blocks} = \lfloor 2n_t/N_b \rfloor - 1$. For turbulent data, a few tens
   of blocks reduce the scatter of the spectrum to about 20 % or less
   ([How SPOD works](#how-spod-works)); about 30 blocks need $N_b \approx n_t/15$. The jet
   has 5000 snapshots, 0.2 time units apart: its block size of 256 gives
   $\lfloor 10\,000/256 \rfloor - 1 = 38$ blocks and
   $\Delta f = 1/(256 \times 0.2) \approx 0.02$, so its peak at 0.234 lies 12 steps above
   zero. If the record cannot give both, record longer, or accept a coarser resolution.
3. **Check the result:** compare the spectra for two block sizes, or for the two halves
   of the record. Peaks that change little are real; a ragged spectrum that changes
   noticeably needs more blocks.

More overlap gives more blocks from the same record, but the blocks then share more
data. With the Hamming window, blocks that overlap by half are nearly independent;
three-quarter overlap doubles the number of blocks but reduces the scatter only by a few
percent ([Harris 1978](https://doi.org/10.1109/PROC.1978.10837)). The default of one
half is therefore a good choice. [Schmidt & Colonius
(2020)](https://doi.org/10.2514/1.J058809) discuss these choices in detail.


## Running SPOD

```bash
fluidmodes spod your_data.csv --block-size 100 --output spod_output
```

Here `your_data.csv` stands for your input file; page 6,
[Preparing your data](6_preparing-your-data.md), shows how to write it. The snapshots
must be evenly spaced in time. The options are:

| Option | Effect |
|--------|--------|
| `--block-size NB` | Snapshots per block, $N_b$ (required). Must be even and at least 4. |
| `--overlap OV` | Fraction of each block shared with the next block, from 0 up to (but not including) 1 (default 0.5). |
| `--modes M` | Number of modes saved at every frequency (default 1). This affects only `modes.npy`, not the eigenvalues. |
| `--no-subtract-mean` | Analyze the raw snapshots instead of the fluctuations. |
| `--plot-frequency F` | Plot modes at the frequency nearest to `F`; repeat the option for each frequency. FluidModes prints the frequency it selected; its messages call the resolved frequencies *bins*. |
| `--plot-modes 1 2 …` | Which saved modes to plot at each requested frequency (default: mode 1). Requires `--plot-frequency`. |
| `--dt DT` | Time step between frames; required for PNG input. |
| `--grid-shape NY NX` | The grid size of the fields in a table or NPZ file, so that modes are plotted as images (see [Preparing your data](6_preparing-your-data.md#fields-on-a-grid)); NPZ files of 2-D fields carry their grid. |
| `--output DIR` | Output directory, which must not exist yet (default: `spod_output`). |
| `--figures DIR` | Directory for the plots (default: `figures/` in the output directory), as for [POD](3_pod.md#running-pod). |
| `--digits D` | Significant digits of the eigenvalues in `eigenvalues.csv`, from 1 to 17 (default: 8). |

For example, saving two modes per frequency and plotting both at the frequencies nearest
to 5 and 12:

```bash
fluidmodes spod your_data.csv --block-size 100 --modes 2 --plot-frequency 5 --plot-frequency 12 --plot-modes 1 2 --output spod_output
```

FluidModes checks that the settings make sense before running the SPOD calculation. It
requires

- an even block size with $4 \le N_b \le n_t$ (odd block sizes are rejected, see
  [Odd block sizes](#odd-block-sizes));
- an overlap that leaves at least one new snapshot per block,
  $n_\mathrm{overlap} \le N_b - 1$;
- at least two blocks; if FluidModes reports "SPOD block size and overlap must produce
  at least two blocks.", the record is too short for the chosen block size: use a longer
  record, a smaller `--block-size`, or a larger `--overlap`;
- at most $\min(n_\mathrm{blocks}, n_\mathrm{dof})$ saved modes.

SPOD also needs at least two degrees of freedom. FluidModes does not check this: for a
table with a single data column, PySPOD stops with an error message from NumPy that does
not name the cause.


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
  energetic, as the two waves of the first example.
- **A smooth spectrum without peaks** indicates energy spread continuously over
  frequency, as in turbulence.
- **A large gap between mode 1 and mode 2** at a frequency (columns `mode_1` and
  `mode_2` of `eigenvalues.csv`) means that a single structure carries most of the
  energy there, as at the peaks of the first example and around the peak of the jet.

FluidModes plots only mode 1. To see the gap between the modes, plot the first few
against frequency:

```python
import matplotlib.pyplot as plt
import numpy as np

table = np.loadtxt("spod_output/eigenvalues.csv", delimiter=",", skiprows=1, ndmin=2)
frequencies = table[:, 0]
eigenvalues = table[:, 1:]                            # column k - 1 is mode k

figure, axis = plt.subplots()
for k, column in enumerate(eigenvalues[:, :3].T, start=1):   # modes 1 to 3
    axis.semilogy(frequencies, column, label=f"mode {k}")
axis.set_xlabel("Frequency")
axis.set_ylabel("SPOD eigenvalue")
axis.legend()
figure.savefig("spod_modes.png", dpi=150)
```

For the turbulent jet, it gives the figure below. Around the peak, mode 1 lies 5 to 11
times above mode 2: one structure dominates. Towards high frequencies, the modes
come closer together, and several structures share the energy.

![SPOD eigenvalues of modes 1 to 3 of the turbulent jet](figures/spod/jet_spod_modes.png)

If two peaks merge, or the spectrum is ragged and changes noticeably when a different
part of the record is analyzed, revisit [Choosing the block size](#choosing-the-block-size).

### Modes

The modes are complex. Each mode is determined only up to a complex phase factor
$e^{i\theta}$ ([page 2](2_basics.md#oscillations-as-complex-numbers)): the real and
imaginary parts shown in a mode plot, one above the other for images wider than tall and
otherwise side by side, are two snapshots of the oscillating structure a quarter of a
period apart, and another run may show them shifted, swapped, or with opposite signs.

**Modes without energy.** If the data contain fewer independent structures at a
frequency than the number of saved modes, the extra modes carry no energy and have no
defined shape. FluidModes stores them as NaN (not a number) in `modes.npy`, reports how
often this happens, and refuses to plot them; [Zero-energy modes](#zero-energy-modes)
gives the exact rule. This typically happens only in noise-free synthetic data.

To work with a mode in Python, select the row of its frequency in `modes.npy`:

```python
import numpy as np

table = np.loadtxt("spod_output/eigenvalues.csv", delimiter=",", skiprows=1, ndmin=2)
frequencies = table[:, 0]
modes = np.load("spod_output/modes.npy")       # [frequency, degree of freedom, mode]

i = np.argmin(np.abs(frequencies - 1.0))       # row of the frequency nearest to 1
mode = modes[i, :, 0]                          # mode 1 there: one complex value per degree of freedom
print(f"f = {frequencies[i]:.4g}, eigenvalue of mode 1 = {table[i, 1]:.4g}")
```


## Good to know

- **Mean subtraction:** SPOD subtracts the temporal mean by default. Without it
  (`--no-subtract-mean`), the mean field adds a large contribution at and, through the
  window, near zero frequency.


## Details for reference

*You do not need this section to read FluidModes' own results. It is for comparing them
with other programs or publications, and it gives the exact rules behind some of
FluidModes' checks.*

### Eigenvalue scaling

SPOD eigenvalues can be normalized in different ways, so values from different programs
are not directly comparable. FluidModes reports them as computed by PySPOD:

- **Units:** the eigenvalues have the units of the squared input data, for example
  m²/s² for velocities.
- **Coherent oscillations:** a structure $A\,\mathrm{Re}\{\phi\,e^{i(2\pi f t + \theta)}\}$
  with a unit-norm spatial pattern $\phi$, oscillating at a resolved frequency $f$
  between zero and the Nyquist frequency, gives an eigenvalue of $A^2/2$, its mean-square
  value, up to spectral leakage from other frequencies. This holds for a standing
  structure (a real $\phi$) and for a travelling one (a complex $\phi$), as the waves of
  the first example show. (For wave 1, $A = 8$: the wave has the size 1 at each of the 64
  probes, where a complex pattern of unit length has the size $1/8$; so $A^2/2 = 32$.)
  At zero frequency (without mean subtraction) and at the Nyquist frequency, whose
  eigenvalues are not doubled (see below), the eigenvalue depends on the phase
  $\theta$; for a real $\phi$ it is $A^2\cos^2\theta$.
- **Sum:** the eigenvalues summed over all modes and frequencies are about $c$ times the
  time-averaged fluctuation energy ([page 2](2_basics.md#energy)), not equal to it. The
  factor $c$, given below, depends on the block size: 1.38 for $N_b = 64$, 1.37 for
  $N_b = 256$, and close to 1.36 for longer blocks. In the first example, the peak of 32
  and its two neighbours of about 6 add up to about $1.38 \times 32$.
- **Comparison with publications:** many publications, and the MATLAB code `spod.m` that
  accompanies [Schmidt & Colonius (2020)](https://doi.org/10.2514/1.J058809), report eigenvalues as **power spectral
  densities**: energy per unit frequency, in squared data units per frequency unit,
  whose sum over modes and frequencies times $\Delta f$ approximately equals the
  time-averaged fluctuation energy. To compare, convert a FluidModes eigenvalue
  $\lambda$ with $\lambda_\mathrm{PSD} = \lambda/(c\,\Delta f)$. The independent
  reference of the [turbulent-jet example](../examples/turbulent_jet_spod/) normalizes
  its Fourier transforms as given below, and agrees with FluidModes to within rounding
  errors.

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
1.36 for long blocks, the value that [Harris (1978)](https://doi.org/10.1109/PROC.1978.10837)
lists. This factor is also why the eigenvalues sum to about $c$ times the
time-averaged fluctuation energy.

**Exact conversion to power spectral densities.**

```math
\lambda_\mathrm{PSD} = \lambda\,\Delta t\,\frac{\left(\sum_j w_j\right)^2}{\sum_j w_j^2} = \frac{\lambda}{c\,\Delta f} .
```

### Zero-energy modes

FluidModes treats a saved mode as a mode without energy if its eigenvalue lies at the
level of rounding errors,

```math
\lambda_k \le \max(n_\mathrm{dof}, n_\mathrm{blocks})\,\varepsilon\,\lambda_1 ,
```

where $\varepsilon \approx 2.2 \times 10^{-16}$ is the machine precision and $\lambda_1$
is the mode-1 eigenvalue at the same frequency, or if PySPOD returns the mode with values
that are not finite. Such modes are stored as NaN in `modes.npy`, and FluidModes reports
for each mode at how many frequencies this happens; their eigenvalues are kept as
computed. In measured or simulated turbulence, noise and broadband content normally give
every mode some energy.

### Odd block sizes

PySPOD 2.0 never doubles the eigenvalues at the highest resolved frequency. For an even
block size, that frequency is the Nyquist frequency and must not be doubled. For an odd
block size, it lies below the Nyquist frequency and does have a negative counterpart, so
its eigenvalues would be about half their correctly scaled value. FluidModes therefore
rejects odd block sizes.

### Rounding of the overlap

FluidModes computes $n_\mathrm{overlap}$ exactly as PySPOD does, with floating-point
arithmetic. For some settings this rounds up to one more shared snapshot than the
formula of [Blocks, overlap, and frequencies](#blocks-overlap-and-frequencies) gives by
hand; for example, $N_b = 20$ with overlap 0.55 shares 12 snapshots, not 11.
FluidModes reports the resulting number of blocks.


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
- Harris, F. J. (1978). On the use of windows for harmonic analysis with the discrete
  Fourier transform. *Proceedings of the IEEE*, 66(1), 51–83.
  [doi:10.1109/PROC.1978.10837](https://doi.org/10.1109/PROC.1978.10837) — The
  properties of the Hamming window and other windows: resolution, leakage, scalloping
  loss, equivalent noise bandwidth, and the effect of overlap.
- Lumley, J. L. (1967). The structure of inhomogeneous turbulent flows. In *Atmospheric
  Turbulence and Radio Wave Propagation* (eds. A. M. Yaglom and V. I. Tatarski),
  pp. 166–178. Nauka, Moscow (no DOI).
- [PySPOD](https://github.com/MathEXLab/PySPOD) — The library FluidModes uses to compute
  SPOD; its documentation is at
  [mathexlab.github.io/PySPOD](https://mathexlab.github.io/PySPOD/).

**Next: [6. Preparing your data](6_preparing-your-data.md)**
