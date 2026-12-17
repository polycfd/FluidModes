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

This page installs FluidModes, introduces the key terms, and walks through a first
example that you can run in a few minutes.


## Installation

FluidModes requires Python 3.10 or later. The commands below download FluidModes with
[git](https://git-scm.com) and install it in a *virtual environment*, a separate Python
installation for this project that keeps its packages apart from your other software.
Without git, download the repository from
[its GitHub page](https://github.com/polycfd/FluidModes) instead, using **Code** and then
**Download ZIP**, unpack it, and change into the unpacked folder in place of the first
two commands:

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

If your system does not know the command `python`, use `python3` instead. Activate the
environment with the `source` (or Windows) command whenever you open a new terminal to
use FluidModes. To run the tests or change the code, install it with
`python -m pip install -e ".[dev]"` instead.


## Key terms

| Term | Meaning |
|------|---------|
| **Snapshot** | The state of the flow at one instant, for example a velocity field or a camera frame. |
| **Degree of freedom** | One number in a snapshot: a probe reading, the value at a grid point, one velocity component at a grid point, or a pixel. A snapshot has $n_\mathrm{dof}$ of them. |
| **Snapshot matrix** | All $n_t$ snapshots side by side as columns: $n_\mathrm{dof}$ rows, $n_t$ columns. |
| **Mean and fluctuations** | The temporal mean is the average snapshot; the fluctuations are the snapshots minus the mean. |
| **Mode** | A spatial pattern that the methods extract from the data. |
| **Energy** | The sum of the squares of the data; a mode's energy measures how much it contributes. |
| **Rank** | The number of modes kept. |
| **Frequency and growth rate** | How fast a structure oscillates, and how fast it grows (positive) or decays (negative). |
| **Spectrum** | A quantity, such as energy, plotted against frequency. |
| **Nyquist frequency** | The highest frequency that evenly spaced snapshots can resolve: $1/(2\Delta t)$ for a time step $\Delta t$. |
| **Statistically stationary** | A flow whose statistics (mean, fluctuation level, spectra) do not change over the record. |


## A first example

This example creates a small dataset with known content, analyzes it with all three
methods, and shows that each method finds what was put in.

### The data

Imagine 64 pressure probes, evenly spaced around a ring, each recording 16 values per
second for 20 seconds. Two waves travel around the ring: a large wave at 1 Hz moving
one way, and a smaller wave at 2.5 Hz moving the other way. A little random noise is
added. Save this script as `make_example_data.py` and run it with
`python make_example_data.py` in a terminal where the virtual environment is active
(NumPy was installed along with FluidModes):

```python
import numpy as np

rng = np.random.default_rng(seed=1)
x = np.linspace(0.0, 2.0 * np.pi, 64, endpoint=False)  # positions of 64 probes
t = np.arange(320) / 16.0                                # 320 snapshots, 16 per second

wave_1 = np.sin(2.0 * x - 2.0 * np.pi * 1.0 * t[:, None])         # 1 Hz, moving right
wave_2 = 0.5 * np.sin(5.0 * x + 2.0 * np.pi * 2.5 * t[:, None])   # 2.5 Hz, moving left
noise = 0.05 * rng.standard_normal((t.size, x.size))
field = wave_1 + wave_2 + noise                          # one row per snapshot

header = "time," + ",".join(f"p{i + 1}" for i in range(x.size))
np.savetxt("example.csv", np.column_stack((t, field)), delimiter=",", header=header, comments="")
```

It writes `example.csv`: a table with a `time` column and one column per probe, one row
per snapshot. This is the format FluidModes reads (see
[Preparing your data](preparing-your-data.md)).

### POD: which patterns carry the energy?

```bash
fluidmodes pod example.csv --rank 10 --plot-modes 1 2 --output example_pod
```

The energy spectrum `example_pod/figures/pod_energy.png` shows two pairs of modes and
then a sharp drop:

![POD energy spectrum of the example](figures/getting-started/pod_energy.png)

Modes 1 and 2 carry 40.0 % and 39.8 % of the fluctuation energy, modes 3 and 4 carry
10.0 % and 9.9 %, and the remaining modes about 0.01 % each: that is the noise. Each
travelling wave appears as a **pair** of modes. Modes 1 and 2 are the same wave pattern,
shifted by a quarter of a wavelength:

![POD mode 1 of the example](figures/getting-started/pod_mode_1.png)
![POD mode 2 of the example](figures/getting-started/pod_mode_2.png)

The [POD page](pod.md#mode-pairs) explains why a travelling wave needs two modes.

### DMD: at which frequencies?

POD showed that four modes carry 99.6 % of the energy, so we ask DMD for four modes.
(Unlike POD, DMD does not subtract the mean by default; here the mean is practically
zero, so both analyze the same data.)

```bash
fluidmodes dmd example.csv --rank 4 --output example_dmd
```

`example_dmd/eigenvalues.csv` lists the frequencies and growth rates of the four modes,
in an order that does not matter:

| Frequency (Hz) | Growth rate (1/s) |
|---------------:|------------------:|
| +1.0000 | −0.0015 |
| −1.0000 | −0.0015 |
| +2.5005 | −0.0084 |
| −2.5005 | −0.0084 |

DMD recovers both frequencies, and growth rates close to zero. Over one oscillation, a
growth rate $g$ changes a wave's size by the factor $e^{g/f}$, here by less than 0.4 %:
neither wave noticeably grows or decays. The small negative values come from the noise;
without it, the growth rates are zero up to rounding errors. Each wave appears as a pair
with frequencies $+f$ and $-f$, which together describe one real oscillation. In
`example_dmd/figures/dmd_eigenvalues.png`, the four eigenvalues lie on the unit circle:

![DMD eigenvalues of the example](figures/getting-started/dmd_eigenvalues.png)

### SPOD: which structures at which frequency?

```bash
fluidmodes spod example.csv --block-size 64 --plot-frequency 1 --output example_spod
```

SPOD splits the 320 snapshots into 9 overlapping blocks of 64 snapshots, which resolves
the frequencies in steps of 0.25 Hz. The spectrum `example_spod/figures/spod_spectrum.png`
has two peaks, at 1 Hz and 2.5 Hz:

![SPOD spectrum of the example](figures/getting-started/spod_spectrum.png)

The peak values, 32.06 and 8.00, are the mean-square values of the two waves summed over
the 64 probes: $64 \times \tfrac{1}{2} = 32$ for the wave of amplitude 1, and
$64 \times \tfrac{1}{2} \times 0.5^2 = 8$ for the wave of amplitude 0.5. The plot
`example_spod/figures/spod_mode_1_frequency_1.png` shows the 1 Hz wave.

### What next?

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


## Choosing a method

- Use **POD** to find the spatial patterns that carry the most energy and to see what
  share of the energy each one carries. The modes and their energies do not depend on
  the order of the snapshots, so POD makes no assumption about how the flow evolves.
- Use **DMD** when you are interested in frequencies and in whether structures grow or
  decay. DMD fits a model that advances each snapshot to the next, so it needs evenly
  spaced snapshots in their correct order.
- Use **SPOD** when the flow is statistically stationary and you want the dominant
  structures at each frequency. SPOD results are averages over several blocks of the
  record, so SPOD needs longer records than POD or DMD.
