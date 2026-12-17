# Getting started with FluidModes

FluidModes is a command-line tool for **modal analysis** of fluid-flow data. You give it
a sequence of snapshots of a flow, from a simulation or an experiment, and it extracts
the spatial structures that dominate the flow and describes how they evolve in time. It
offers three methods:

| Method | Question it answers | What you get |
|--------|--------------------|--------------|
| [POD](pod.md) | Which spatial patterns carry the most energy? | Modes ranked by energy, with their time histories |
| [DMD](dmd.md) | Which patterns oscillate, at which frequencies, and do they grow or decay? | Modes with frequencies and growth rates |
| [SPOD](spod.md) | At each frequency, which structures carry the most energy? | An energy spectrum and modes at each frequency |

This page installs FluidModes and walks through a first example that you can run in a
few minutes. The example explains the terms it uses, and a list of
[key terms](#key-terms) follows it.


## Installation

FluidModes requires Python 3.10 or later. The commands below download FluidModes with
[git](https://git-scm.com) and install it in a *virtual environment*, a separate Python
installation for this project that keeps its packages apart from your other software.
Without git, download the repository from
[its GitHub page](https://github.com/polycfd/FluidModes) instead, using **Code** and then
**Download ZIP**, unpack it, and change into the unpacked folder in place of the first
two commands. If your system does not know the command `python`, use `python3` instead.

```bash
git clone https://github.com/polycfd/FluidModes.git
cd FluidModes
python -m venv .venv
source .venv/bin/activate          # on Windows: .venv\Scripts\activate
python -m pip install .
```

Check that the installation works:

```bash
fluidmodes --version
```

Activate the environment with the `source` (or Windows) command whenever you open a new
terminal to use FluidModes. To run the tests or change the code, install it with
`python -m pip install -e ".[dev]"` instead.


## A first example

This example creates a small dataset with known content, analyzes it with all three
methods, and shows that each method finds what was put in.

### The data

Imagine 64 pressure probes, evenly spaced around a ring, each recording 16 values per
second for 20 seconds. The 64 readings taken at one instant form a **snapshot**, and
each reading is one **degree of freedom** of the snapshot (here simply one number in
it). At the probe at the angle $x$ (in radians, from 0 to $2\pi$ around the ring), the
pressure at the time $t$ is

```math
p(x, t) = \sin(2x - 2\pi \cdot 1\,\mathrm{Hz} \cdot t) + 0.5\,\sin(5x + 2\pi \cdot 2.5\,\mathrm{Hz} \cdot t) + \text{noise} .
```

This is what the analyses should find:

- **wave 1:** amplitude 1, two wavelengths around the ring, 1 Hz, travelling towards
  larger $x$;
- **wave 2:** amplitude 0.5, five wavelengths around the ring, 2.5 Hz, travelling
  towards smaller $x$;
- **noise:** random values with a standard deviation of 0.05.

Save this script as `make_example_data.py` and run it with
`python make_example_data.py` in a terminal where the virtual environment is active
(NumPy was installed along with FluidModes):

```python
import numpy as np

rng = np.random.default_rng(seed=1)
x = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)  # angles of 64 probes
t = np.arange(320) / 16.0                                # 320 snapshots, 16 per second

wave_1 = np.sin(2.0 * x - 2.0 * np.pi * 1.0 * t[:, None])         # 1 Hz, towards larger x
wave_2 = 0.5 * np.sin(5.0 * x + 2.0 * np.pi * 2.5 * t[:, None])   # 2.5 Hz, towards smaller x
noise = 0.05 * rng.standard_normal((t.size, x.size))
field = wave_1 + wave_2 + noise                          # one row per snapshot

header = "time," + ",".join(f"p{i + 1}" for i in range(x.size))
np.savetxt("example.csv", np.column_stack((t, field)), delimiter=",", header=header, comments="")
```

It writes `example.csv`: a table with a `time` column and one column per probe, `p1` to
`p64`, and one row per snapshot. This is the format FluidModes reads (see
[Preparing your data](preparing-your-data.md)).

### POD: which patterns carry the energy?

POD finds fixed spatial patterns, called **modes**, that carry the most **energy**: the
sum of the squares of the fluctuations, that is, of the data minus their time average at
each probe (see [Energy](basics.md#energy)). `--rank 10` keeps the 10 most energetic
modes, and `--plot-modes` and `--plot-coefficients` plot modes 1 and 2 and how strongly
each is present over time. `--output` names a new folder for the results; it must not
exist yet, so delete it, or choose another name, before you run a command again.

```bash
fluidmodes pod example.csv --rank 10 --plot-modes 1 2 --plot-coefficients 1 2 --output example_pod
```

The energy spectrum `example_pod/figures/pod_energy.png` shows the energy fraction of
each mode (0.4 means 40 %) against the mode number, on a logarithmic vertical axis. It
shows two pairs of modes and then a sharp drop:

![POD energy spectrum of the example](figures/getting-started/pod_energy.png)

Modes 1 and 2 carry 39.96 % and 39.78 % of the energy, modes 3 and 4 carry 9.97 % and
9.93 %, together 99.64 %, and the remaining modes about 0.01 % each: that is the noise.
(The terminal reports 99.70 %, the share of all 10 kept modes.) This matches the input:
the amplitudes 1 and 0.5 give energies in the ratio $1^2 : 0.5^2 = 4 : 1$, so about 80 %
for wave 1 and 20 % for wave 2, each split evenly over a pair of modes.

Each travelling wave needs a **pair** of modes, because it is the combination of two
fixed patterns:

```math
\sin(2x - 2\pi t) = \sin(2x)\cos(2\pi t) - \cos(2x)\sin(2\pi t) .
```

The patterns $\sin(2x)$ and $\cos(2x)$ are shifted by a quarter wavelength, and their
strengths by a quarter period (see
[Travelling and standing waves](basics.md#travelling-and-standing-waves)). Modes 1 and 2
are wave 1: the same pattern, repeated twice around the ring, and shifted by 8 probes, a
quarter of the 32-probe wavelength. (Modes 3 and 4, not plotted, repeat five times
around the ring: they are wave 2.) The horizontal axis numbers the probes from 0, so
index 0 is probe `p1`.

![POD mode 1 of the example](figures/getting-started/pod_mode_1.png)
![POD mode 2 of the example](figures/getting-started/pod_mode_2.png)

Each mode is a list of 64 numbers, scaled so that the sum of their squares is 1. A sine
of amplitude $a$ has the average square $a^2/2$ (see [Oscillations](basics.md#oscillations)),
so $64 \times a^2/2 = 1$ gives $a = \sqrt{2/64} \approx 0.18$: the values in the plots.
How strongly a mode is present at each instant is given by its **temporal
coefficient**, here about ±5.7. A mode times its coefficient, with amplitude
$0.18 \times 5.7 \approx 1$, is one of the two fixed-pattern waves into which wave 1
splits. Both coefficients oscillate 20 times in the 20-second record, at 1 Hz, and a
quarter period apart: each is near zero when the other is near a peak or trough.

![POD coefficient 1 of the example](figures/getting-started/pod_coefficient_1.png)
![POD coefficient 2 of the example](figures/getting-started/pod_coefficient_2.png)

The sign of a POD mode is arbitrary: a mode and its coefficient can both be flipped
without changing their product. Your plots may therefore look flipped.

### DMD: at which frequencies?

DMD finds patterns that each oscillate at a single frequency and grow or decay. Because
DMD works with complex numbers, each oscillation of real-valued data takes two DMD
modes (see [Oscillations as complex numbers](basics.md#oscillations-as-complex-numbers)),
and a mean that is not zero takes one more, unless it is subtracted. POD found two
waves, and the mean is practically zero, so we ask DMD for `--rank 4`. (Unlike POD, DMD
does not subtract the mean by default; here, both analyze practically the same data.)

```bash
fluidmodes dmd example.csv --rank 4 --output example_dmd
```

`example_dmd/eigenvalues.csv` has one row per mode, in an order that does not matter.
Two of its columns are the frequency (`frequency_cycles_per_input_time`) and the growth
rate (`growth_rate_per_input_time`); the [DMD page](dmd.md#output-files) explains the
others. With time in seconds, they are in Hz and 1/s:

| Frequency (Hz) | Growth rate (1/s) |
|---------------:|------------------:|
| +1.0000 | −0.0015 |
| −1.0000 | −0.0015 |
| +2.5005 | −0.0084 |
| −2.5005 | −0.0084 |

DMD recovers both frequencies, and growth rates close to zero. A mode's size changes in
time as $e^{g t}$ for a growth rate $g$ (see [Growth and decay](basics.md#growth-and-decay)),
and over one period, $1/\lvert f\rvert$, by the factor $e^{g/\lvert f\rvert}$: here by
less than 0.4 %, so neither wave noticeably grows or decays. The small negative values
come from the noise; without it, the growth rates are zero up to rounding errors.

Each wave appears as a pair of modes with the frequencies $+f$ and $-f$. This pair is
not POD's pair, and its sign says nothing about the direction in which the wave
travels. A single complex DMD mode already holds the whole travelling wave; its partner
at $-f$ is its mirror image, which makes the sum of the two real (see
[Oscillations as complex numbers](basics.md#oscillations-as-complex-numbers)).

DMD fits a matrix that advances each snapshot to the next one, and each DMD mode belongs
to one of its **eigenvalues**: a complex number that states how the mode changes from
one snapshot to the next. Its distance from zero is the factor by which the mode grows
or shrinks per time step, here $1/16$ s, and its angle is how far the mode advances in
its cycle per time step. In `example_dmd/figures/dmd_eigenvalues.png`, the four
eigenvalues lie on the unit circle, so the modes neither grow nor shrink. The two points
nearer the real axis, at ±22.5°, are wave 1, which advances by 360°/16 = 22.5° per time
step; the other two, at ±56.3°, are wave 2, which advances by 2.5 × 22.5° = 56.25°.

![DMD eigenvalues of the example](figures/getting-started/dmd_eigenvalues.png)

### SPOD: which structures at which frequency?

SPOD cuts the record into pieces, called **blocks**. In each block, it splits the signal
of every probe into oscillations at the frequencies 0, 0.25, 0.5, …, 8 Hz: the
multiples of 1/(4 s), up to half the sampling rate of 16 per second, the Nyquist
frequency (see [Sampling](basics.md#sampling)). At each frequency, it finds the patterns
that carry the most energy, averaged over all blocks to reduce the effect of noise. Here,
each block holds 64 snapshots, that is 4 seconds, and by default the blocks overlap by
half: they start at snapshots 0, 32, 64, …, 256, which gives 9 blocks.
`--plot-frequency` requests mode plots at a frequency; repeat it for each frequency:

```bash
fluidmodes spod example.csv --block-size 64 --plot-frequency 1 --plot-frequency 2.5 --output example_spod
```

The spectrum `example_spod/figures/spod_spectrum.png` shows, at each frequency, the
energy of the most energetic SPOD mode, mode 1. The plot calls it the *leading SPOD
eigenvalue*, because SPOD computes these energies as the eigenvalues of a matrix; they
are energies, not related to the eigenvalues of DMD. The frequency axis is in Hz, and
the line joins values that exist every 0.25 Hz. The spectrum has two peaks, at 1 Hz and
2.5 Hz:

![SPOD spectrum of the example](figures/getting-started/spod_spectrum.png)

SPOD uses the time-averaged energy: the sum of squares divided by the number of
snapshots (see [Energy](basics.md#energy)). A sine of amplitude $A$ has the average
square $A^2/2$, so wave 1, summed over the 64 probes, has $64 \times \tfrac{1}{2} = 32$,
and wave 2 has $64 \times \tfrac{1}{2} \times 0.5^2 = 8$: the peak values, 32.06 and
8.00. Their ratio, 4 : 1, is the same as that of POD's 80 % and 20 %.

The values next to each peak, about 6 beside 1 Hz and 1.5 beside 2.5 Hz, are not further
waves. SPOD multiplies each block by a smooth weighting, a *window*, which makes each
wave also appear, about a fifth as strong, at the neighbouring frequencies (see
[SPOD: The steps](spod.md#the-steps) for why the window is used). The peak itself holds
the wave's full energy, so read the peaks alone. The flat floor at about $10^{-3}$ is the
noise.

The mode plots are numbered in the order of the requested frequencies:
`example_spod/figures/spod_mode_1_frequency_1.png` shows mode 1 at the first requested
frequency, 1 Hz, and `spod_mode_1_frequency_2.png` at the second, 2.5 Hz. SPOD modes are
complex. The plot shows the real and imaginary parts, two snapshots of the wave a
quarter period apart (see
[Oscillations as complex numbers](basics.md#oscillations-as-complex-numbers)). A quarter
period later, the travelling wave has moved by a quarter wavelength, so the two parts
are the same sine, shifted by 8 probes: this one complex mode holds what POD needed
modes 1 and 2 for.

![SPOD mode 1 of the example at 1 Hz](figures/getting-started/spod_mode_1_frequency_1.png)

The values, about ±0.125, are smaller than POD's ±0.18, because the real and imaginary
parts share the unit length: the 64 complex values each have a size of about
$1/8 = 0.125$, and $64 \times 0.125^2 = 1$. The phase of an SPOD mode is arbitrary, so your plot may show
the two parts shifted, swapped, or with opposite signs.


## Key terms

| Term | Meaning |
|------|---------|
| **Snapshot** | The state of the flow at one instant, for example a velocity field or a camera frame. |
| **Degree of freedom** | One number in a snapshot: a probe reading, the value at a grid point, one velocity component at a grid point, or a pixel. A snapshot has $n_\mathrm{dof}$ of them. |
| **Snapshot matrix** | All $n_t$ snapshots side by side as columns: $n_\mathrm{dof}$ rows, $n_t$ columns. (In a CSV file, each snapshot is a row.) |
| **Mean and fluctuations** | The mean is the average of all snapshots at each point; the fluctuations are the snapshots minus the mean. |
| **Mode** | A fixed spatial pattern that a method extracts from the data. |
| **Temporal coefficient** | How strongly a POD mode is present at each instant. |
| **Energy** | The sum of the squares of the data, usually of the fluctuations; SPOD uses its time average. See [Energy](basics.md#energy). |
| **Rank** | The number of modes kept. Fewer modes give a simpler description, which leaves out weak patterns and noise. |
| **Frequency and growth rate** | How fast a structure oscillates, and how fast it grows (positive) or decays (negative). In DMD, frequencies come in pairs $+f$ and $-f$. |
| **DMD eigenvalue** | A complex number per DMD mode: its distance from zero gives the growth or decay per time step, its angle the frequency. |
| **SPOD eigenvalue** | The time-averaged energy of an SPOD mode at one frequency. |
| **Spectrum** | A quantity, such as energy, plotted against frequency. (POD's energy spectrum is plotted against the mode number instead.) |
| **Block** | A piece of the record that SPOD analyzes; SPOD averages over all blocks. |
| **Nyquist frequency** | $1/(2\Delta t)$ for the time step $\Delta t$: snapshots can only represent oscillations below it, and faster ones appear at false, lower frequencies (see [Sampling](basics.md#sampling)). |
| **Statistically stationary** | A flow whose statistics (mean, fluctuation level, spectra) do not change over the record. |


## Choosing a method

- **POD:** the spatial patterns that carry the most energy, and the share of each. It
  does not use the order of the snapshots: shuffling them only shuffles the
  coefficients.
- **DMD:** frequencies, and whether structures grow or decay. It needs evenly spaced
  snapshots in their correct order.
- **SPOD:** the dominant structures at each frequency of a statistically stationary
  flow. It needs evenly spaced snapshots and averages over blocks, so it needs longer
  records than POD or DMD.

[Interpreting results](interpretation.md) compares the methods in more detail.


## What next?

- For the ideas behind the methods (oscillations and waves, complex numbers, sampling,
  and energy), read [Basics](basics.md).
- To analyze your own data, read [Preparing your data](preparing-your-data.md).
- To understand the methods and their output in depth, read [POD](pod.md) first, then
  [DMD](dmd.md) and [SPOD](spod.md).
- [Interpreting results](interpretation.md) compares the methods and lists common
  pitfalls.

Every command lists its options with `--help`, for example `fluidmodes pod --help`. Each
run writes its results to the directory given with `--output`, which must not exist yet,
and its plots to `figures/` in that directory, so FluidModes never overwrites earlier
results.
