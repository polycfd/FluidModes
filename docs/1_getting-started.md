# 1. Getting started

FluidModes is a command-line tool for **modal analysis** of fluid-flow data. You give it
a sequence of **snapshots** of a flow, each one the state of the flow at one instant,
from a simulation or an experiment. FluidModes describes this flow as a few fixed
spatial patterns, called **modes**, whose strengths change in time. It offers three
methods:

| Method | Question it answers |
|--------|---------------------|
| [POD](3_pod.md) | Which spatial patterns carry the most energy? |
| [DMD](4_dmd.md) | Which patterns oscillate, at which frequencies, and do they grow or decay? |
| [SPOD](5_spod.md) | At each frequency, which patterns carry the most energy? |

This page installs FluidModes and runs all three methods on a small example whose
content is known, so that you can see that each method finds what was put in. The next
page, [2. Basics](2_basics.md), explains why the results look the way they do.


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

### The data

Imagine 64 pressure probes, evenly spaced around a ring, each recording 16 values per
second for 20 seconds. The 64 readings taken at one instant form a snapshot. At the probe
at the angle $x$ (in radians, from 0 to $2\pi$ around the ring), the pressure at the
time $t$ is

```math
p(x, t) = \sin(2x - 2\pi \cdot 1\,\mathrm{Hz} \cdot t) + 0.5\,\sin(5x + 2\pi \cdot 2.5\,\mathrm{Hz} \cdot t) + \text{noise} .
```

These are two waves that travel around the ring, plus some noise. This is what the
analyses should find:

- **wave 1:** amplitude 1, two wavelengths around the ring, 1 Hz;
- **wave 2:** amplitude 0.5, five wavelengths around the ring, 2.5 Hz;
- **noise:** small random values.

Save this script as `make_example_data.py` and run it with
`python make_example_data.py` in a terminal where the virtual environment is active
(NumPy was installed along with FluidModes):

```python
import numpy as np

rng = np.random.default_rng(seed=1)
x = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)  # angles of 64 probes
t = np.arange(320) / 16.0                                # 320 snapshots, 16 per second

wave_1 = np.sin(2.0 * x - 2.0 * np.pi * 1.0 * t[:, None])         # 1 Hz
wave_2 = 0.5 * np.sin(5.0 * x + 2.0 * np.pi * 2.5 * t[:, None])   # 2.5 Hz
noise = 0.05 * rng.standard_normal((t.size, x.size))
field = wave_1 + wave_2 + noise                          # one row per snapshot

header = "time," + ",".join(f"p{i + 1}" for i in range(x.size))
np.savetxt("example.csv", np.column_stack((t, field)), delimiter=",", header=header, comments="")
```

It writes `example.csv`: a table with a `time` column and one column per probe, `p1` to
`p64`, and one row per snapshot. This is the format FluidModes reads.

### POD: which patterns carry the energy?

POD finds the modes that carry the most **energy**. Here, energy measures how strongly
the pressure fluctuates: it is the sum of the squares of the data, after their average
over time has been subtracted at each probe.

```bash
fluidmodes pod example.csv --rank 10 --plot-modes 1 2 --plot-coefficients 1 2 --output example_pod
```

`--rank 10` keeps the 10 most energetic modes, and `--plot-modes` and
`--plot-coefficients` plot modes 1 and 2 and how strongly each is present over time.
`--output` names a new folder for the results and plots; it must not exist yet, so
delete it, or choose another name, before you run a command again.

The plot `example_pod/figures/pod_energy.png` shows the share of the energy of each mode
(0.4 means 40 %) against the mode number:

![POD energy spectrum of the example](figures/getting-started/pod_energy.png)

Modes 1 and 2 carry about 40 % of the energy each, modes 3 and 4 about 10 % each, and
the remaining modes almost nothing: that is the noise. This matches the input. The
energy grows with the square of the amplitude, so the amplitudes 1 and 0.5 give the
ratio $1^2 : 0.5^2 = 4 : 1$: 80 % for wave 1 and 20 % for wave 2. Each wave is described
by a **pair** of modes.

Modes 1 and 2 are wave 1. Both show its pattern, two wavelengths around the ring, but
shifted relative to each other by a quarter wavelength (the horizontal axis numbers the
probes from 0):

![POD mode 1 of the example](figures/getting-started/pod_mode_1.png)
![POD mode 2 of the example](figures/getting-started/pod_mode_2.png)

The strengths of the two modes over time, their *coefficients*, oscillate 20 times in
the 20-second record, at 1 Hz, and a quarter period apart:

![POD coefficient 1 of the example](figures/getting-started/pod_coefficient_1.png)
![POD coefficient 2 of the example](figures/getting-started/pod_coefficient_2.png)

Why a travelling wave needs two modes, a quarter wavelength and a quarter period apart,
is explained on [page 2](2_basics.md#travelling-and-standing-waves). The sign of a POD
mode is arbitrary, so your plots may look flipped.

### DMD: at which frequencies?

DMD finds modes that each oscillate at a single frequency and may grow or decay. It
needs two modes for every oscillating wave ([page 2](2_basics.md#oscillations-as-complex-numbers)
explains why), so for the two waves we ask for `--rank 4`:

```bash
fluidmodes dmd example.csv --rank 4 --output example_dmd
```

The table `example_dmd/eigenvalues.csv` has one row per mode. Two of its columns are the
frequency (`frequency_cycles_per_input_time`) and the growth rate
(`growth_rate_per_input_time`); with time in seconds, they are in Hz and 1/s:

| Frequency (Hz) | Growth rate (1/s) |
|---------------:|------------------:|
| +1.0000 | −0.0015 |
| −1.0000 | −0.0015 |
| +2.5005 | −0.0084 |
| −2.5005 | −0.0084 |

DMD finds both frequencies. Each wave appears twice, with a positive and a negative
frequency; the sign does not say in which direction the wave travels, and
[page 2](2_basics.md#oscillations-as-complex-numbers) explains what it means. The
growth rates are close to zero: neither wave grows or decays. (Their small negative
values come from the noise.)

The plot `example_dmd/figures/dmd_eigenvalues.png` shows one point for each mode. Points
on the circle belong to modes that neither grow nor decay; the [DMD page](4_dmd.md)
explains this plot.

![DMD eigenvalues of the example](figures/getting-started/dmd_eigenvalues.png)

### SPOD: which structures at which frequency?

SPOD cuts the record into overlapping pieces, called *blocks*, here of 64 snapshots
(4 seconds) each, and averages over them. For every frequency, it finds the patterns
that carry the most energy. `--plot-frequency` asks for a plot of the modes at a
frequency; repeat it for each frequency:

```bash
fluidmodes spod example.csv --block-size 64 --plot-frequency 1 --plot-frequency 2.5 --output example_spod
```

The plot `example_spod/figures/spod_spectrum.png` shows, for every frequency, the energy
of the strongest pattern. (The plot calls it the *leading SPOD eigenvalue*; the
[SPOD page](5_spod.md) explains the name.) It has two peaks, at 1 Hz and 2.5 Hz:

![SPOD spectrum of the example](figures/getting-started/spod_spectrum.png)

The peaks are 32 and 8. SPOD gives the energy as an average over time: a wave of
amplitude $A$ has the average square $A^2/2$ at each probe, so wave 1 has
$64 \times 1^2/2 = 32$ over the 64 probes, and wave 2 has $64 \times 0.5^2/2 = 8$. The
ratio is again 4 : 1, as in POD. The smaller values right next to each peak are not
further waves; the [SPOD page](5_spod.md#the-steps) explains where they come from.

The mode plots are numbered in the order of the requested frequencies, so
`example_spod/figures/spod_mode_1_frequency_1.png` shows mode 1 at 1 Hz, and
`spod_mode_1_frequency_2.png` at 2.5 Hz. The plot at 1 Hz shows wave 1. SPOD modes are
complex numbers, so the plot shows two parts, here the same wave pattern shifted by a
quarter wavelength; [page 2](2_basics.md#oscillations-as-complex-numbers) explains why.

![SPOD mode 1 of the example at 1 Hz](figures/getting-started/spod_mode_1_frequency_1.png)


## What you have seen

| Method | What it found | What was put in |
|--------|---------------|-----------------|
| POD | Two pairs of modes with 80 % and 20 % of the energy | Two travelling waves with amplitudes 1 and 0.5 |
| DMD | Frequencies ±1 Hz and ±2.5 Hz, no growth or decay | Waves at 1 Hz and 2.5 Hz of constant amplitude |
| SPOD | Energy peaks of 32 at 1 Hz and 8 at 2.5 Hz | The same waves, $64 \times A^2/2$ each |

Some results raised questions: why a wave needs two POD modes, why DMD gives each
frequency twice, and why SPOD modes have two parts. They all have the same answers, on
the next page.

**Next: [2. Basics](2_basics.md)**, then [3. POD](3_pod.md), [4. DMD](4_dmd.md),
[5. SPOD](5_spod.md), [6. Preparing your data](6_preparing-your-data.md), and
[7. Interpreting results](7_interpretation.md).

Every command lists its options with `--help`, for example `fluidmodes pod --help`.
