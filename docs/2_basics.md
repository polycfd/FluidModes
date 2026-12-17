# 2. Basics: oscillations, waves, and sampling

[Page 1](1_getting-started.md) showed what the three methods find in a small example.
This page explains the ideas behind those results, using the same example throughout,
and answers the three questions that page 1 left open: why a travelling wave needs two
POD modes, why DMD gives each frequency twice, and why SPOD modes have two parts.

All three methods describe a flow in the same way: as a sum of **fixed spatial
patterns**, called **modes**, each multiplied by a **strength that changes in time**:

```math
\text{snapshot at time } t \;\approx\; a_1(t)\,\phi_1 + a_2(t)\,\phi_2 + a_3(t)\,\phi_3 + \dots
```

Here $\phi_k$ is a mode and $a_k(t)$ its strength. (When the mean of the snapshots is
subtracted first, as POD and SPOD do by default, the sum describes the snapshot minus
the mean.) The methods differ in how they choose the modes and in how the strengths may
change: in POD, the modes are ranked by their energy; in DMD, the strength of each mode
oscillates at a single frequency and may grow or decay; and SPOD finds, separately at
each frequency, the patterns that carry the most energy on average.
(Engineers who know *modal analysis* from structural mechanics, where it finds the
vibration modes of a structure, will recognize the idea; here, the modes are found from
measured or simulated data.)


## Oscillations

At a single point, for example the pressure fluctuation (the pressure minus its mean)
measured by a probe behind a cylinder, an oscillating signal can be written as

```math
s(t) = A\cos(2\pi f t + \theta) .
```

- The **amplitude** $A$ is the largest deviation from zero.
- The **frequency** $f$ is the number of cycles per unit of time. With time in seconds,
  it is in hertz (Hz). FluidModes gives frequencies in cycles per unit of the time in
  your data.
- The **period** $T = 1/f$ is the duration of one cycle.
- The **phase** $\theta$, in radians, states where in its cycle the oscillation is at
  $t = 0$. A positive phase shifts the whole curve to earlier times, by $\theta/(2\pi f)$.

The figure shows such a signal (solid) together with the same oscillation without a
phase shift (dashed):

![An oscillation with its amplitude, period, and phase shift](figures/basics/oscillation.png)

Averaged over whole periods, the square of this signal is $A^2/2$, its **mean square**,
because $\cos^2\beta = \tfrac{1}{2}(1 + \cos 2\beta)$ and the cosine averages to zero.
(Its square root, $A/\sqrt{2}$, is the root-mean-square or RMS value.)

Measured and simulated signals are sums of many such oscillations, with different
frequencies, amplitudes, and phases, often together with noise. In the example of
page 1, every probe records two oscillations, one at 1 Hz with the amplitude 1 and one
at 2.5 Hz with the amplitude 0.5, plus noise.


## Energy

Most flows have a **mean**, the average over all snapshots at each point, and
**fluctuations**, the snapshots minus the mean. In modal analysis, **energy** means a
sum of squares of the data, usually of the fluctuations, over all *degrees of freedom*:
the numbers in a snapshot, such as probe readings, values at grid points, or pixels. It
has the units of the squared data, for example m²/s² for velocities. For velocity
components on a uniform grid and a fluid of constant density, it is proportional to the
kinetic energy of the fluctuations, hence the name; for pressure or brightness data,
*energy* is just the name of this sum of squares.

Because it is a sum of squares, the energy grows with the square of the amplitude. In the
example, the two waves, of amplitude 1 and 0.5, therefore have energies in the ratio
$1^2 : 0.5^2 = 4 : 1$: this is why POD found 80 % of the energy in the modes of wave 1
and 20 % in those of wave 2.

FluidModes uses two versions of the energy:

- **POD** sums the squares over all degrees of freedom and **all snapshots**. The
  **energy fraction** of a POD mode is its share of this sum. The sum grows with the
  length of the record.
- **SPOD** uses the **time-averaged** energy: the same sum divided by the number of
  snapshots $n_t$, that is, the mean square of the fluctuations, summed over all degrees
  of freedom. It does not grow with the length of the record, so it can be compared
  between records. SPOD distributes it over the frequencies, though not exactly
  ([page 5](5_spod.md#the-first-example-revisited) explains why); energy plotted against
  frequency is called a **spectrum**.

For a single oscillation of amplitude $A$ at one point, the time-averaged energy is its
mean square, $A^2/2$. Wave 1 of the example, with the amplitude 1 at 64 probes,
therefore has the time-averaged energy $64 \times \tfrac{1}{2} = 32$: the height of the
1 Hz peak in the SPOD spectrum of page 1.


## Travelling and standing waves

Now look at many points at once, for example at probes along a line at positions $x$.
Waves along this line are described by their **wavenumber** $\kappa$ (kappa): the
**wavelength**, the distance after which the pattern repeats, is $2\pi/\kappa$. Two
kinds of waves behave very differently:

- A **standing wave**, $\sin(\kappa x)\cos(2\pi f t)$, has a fixed pattern,
  $\sin(\kappa x)$, whose strength, $\cos(2\pi f t)$, rises, falls, and changes sign. Its
  zeros stay in place. A plucked guitar string vibrates like this.
- A **travelling wave**, $\sin(\kappa x - 2\pi f t)$, keeps its shape and moves. A
  crest, where $\kappa x - 2\pi f t$ has a fixed value, moves to larger $x$ as $t$ grows,
  by one wavelength per period. Water waves on the open sea and the vortices that a
  cylinder sheds into its wake move like this, and so do the two waves of the example.

The figure shows both waves at four instants, an eighth of a period apart. The
travelling wave moves to the right. The standing wave keeps its zeros: it shrinks to
zero at $t = T/4$ (the flat line) and then comes back with the opposite sign.

![A travelling and a standing wave at four instants](figures/basics/waves.png)

With $\sin(a - b) = \sin a\cos b - \cos a\sin b$, a travelling wave can be written as a
combination of two standing waves:

```math
\sin(\kappa x - 2\pi f t) = \sin(\kappa x)\cos(2\pi f t) - \cos(\kappa x)\sin(2\pi f t) .
```

The two fixed patterns, $\sin(\kappa x)$ and $\cos(\kappa x) = \sin(\kappa x + \pi/2)$,
are shifted relative to each other by a quarter wavelength, and their strengths,
$\cos(2\pi f t)$ and $-\sin(2\pi f t)$, by a quarter period.

One fixed pattern is not enough for a travelling wave: with a single pattern, every
snapshot would be a scaled copy of that pattern, and its zeros would stay in place, but
the zeros of a travelling wave move. A description by fixed patterns with changing
strengths therefore needs **two patterns for a travelling wave**, but only one for a
standing wave.

This answers the first question of page 1. Wave 1 of the example,
$\sin(2x - 2\pi \cdot 1\,\mathrm{Hz} \cdot t)$, is the combination of the patterns
$\sin(2x)$ and $\cos(2x)$ with strengths that oscillate at 1 Hz, a quarter period apart.
POD's modes 1 and 2 are such a pair of patterns, shifted by a quarter wavelength, and
their coefficients oscillate a quarter period apart, as the plots on page 1 showed.


## Oscillations as complex numbers

DMD and SPOD describe oscillations with complex numbers, because this makes their
mathematics much simpler. Four facts are enough to read their results.

**1. A point that turns.** In the complex plane, the real part of a number is plotted
horizontally and its imaginary part vertically. Euler's formula,

```math
e^{i\alpha} = \cos\alpha + i\sin\alpha ,
```

says that $e^{i\alpha}$ is the point on the *unit circle* (the circle of radius 1
around zero) at the angle $\alpha$, measured in radians anticlockwise from the positive
real axis. With $\alpha = 2\pi f t$, the point $e^{2\pi i f t}$ moves around the circle
once per period. In complex form, a frequency can also be negative: for $f > 0$ the
point turns anticlockwise, for $f < 0$ clockwise. The sign of the frequency only says in
which direction the point turns.

**2. A real oscillation is a pair.** Because the cosine is even and the sine odd,
$e^{-i\alpha} = \cos\alpha - i\sin\alpha$: this point is the mirror image of
$e^{i\alpha}$ in the real axis, and it turns the other way. Adding the two, the
imaginary parts cancel:

```math
\cos(2\pi f t) = \tfrac{1}{2}\left(e^{2\pi i f t} + e^{-2\pi i f t}\right) .
```

Two numbers like these, with the same real part and opposite imaginary parts, are called
*complex conjugates*. In the figure, the dotted lines add the two arrows tip to tail:
their vertical parts cancel, and the sum lies on the real axis.

![Two points turning in opposite directions on the unit circle, and their sum](figures/basics/unit_circle.png)

In complex form, a real oscillation at the frequency $f$ therefore consists of two
parts, one at $+f$ and one at $-f$. Your data are real, so whenever DMD finds a complex
part at $+f$, it also finds its conjugate at $-f$; otherwise its result would have an
imaginary part. SPOD, in contrast, gives only frequencies $f \ge 0$ and adds what it
finds at $-f$ to what it finds at $+f$.

This answers the second question of page 1. DMD found the frequencies $\pm 1$ Hz and
$\pm 2.5$ Hz: two waves, each described by a pair. The sign of a DMD frequency says
nothing about the direction in which a wave travels; both members of a pair describe the
same wave.

**3. A complex mode shows two snapshots.** A complex mode $\phi$, as computed by DMD and
SPOD, has a complex number at every point. Their real parts form one spatial pattern,
$\phi_\mathrm{r}$, and their imaginary parts another, $\phi_\mathrm{i}$. A mode at $+f$
and its conjugate partner at $-f$ together give twice the real part,
$2\,\mathrm{Re}\{\phi\,e^{2\pi i f t}\}$, where $\mathrm{Re}\{z\}$ denotes the real part
of $z$. With $\beta = 2\pi f t$, the product
$(\phi_\mathrm{r} + i\phi_\mathrm{i})(\cos\beta + i\sin\beta)$ has the real part
$\phi_\mathrm{r}\cos\beta - \phi_\mathrm{i}\sin\beta$, so

```math
\mathrm{Re}\{\phi\,e^{2\pi i f t}\} = \phi_\mathrm{r}\cos(2\pi f t) - \phi_\mathrm{i}\sin(2\pi f t) .
```

At $t = 0$, this is $\phi_\mathrm{r}$; a quarter period earlier, at $t = -T/4$, it is
$\phi_\mathrm{i}$. The real and imaginary parts shown in the mode plots of DMD and SPOD
are therefore two snapshots of the same oscillating structure, a quarter period apart.
For a travelling wave, $\phi_\mathrm{r}$ and $\phi_\mathrm{i}$ are the same pattern,
shifted by a quarter wavelength, like $\sin(\kappa x)$ and $\cos(\kappa x)$ above: one
complex mode holds the two patterns for which POD needs two real modes.

This answers the third question of page 1. The SPOD mode at 1 Hz shows wave 1 twice,
as two sine waves shifted by a quarter wavelength: its real and imaginary parts, two
snapshots of the wave a quarter period apart.

**4. The phase is arbitrary.** Multiplying $\phi$ by $e^{i\theta}$ gives
$\mathrm{Re}\{\phi\,e^{i(2\pi f t + \theta)}\}$: the same oscillation, only started at
a different point of its cycle. Nothing in the data marks which instant of the cycle is
the start, so a method picks one, and a complex mode is only fixed up to such a factor.
Two runs or two programs can therefore give real and imaginary parts that look
different, for example swapped or with opposite signs. Only the oscillating structure
as a whole has a meaning, not the way it is split into the two parts.


## Growth and decay

Not every oscillation keeps its size. One whose amplitude grows or decays exponentially
is

```math
s(t) = A\,e^{g t}\cos(2\pi f t + \theta) ,
```

with the **growth rate** $g$, in 1 per unit of time: positive for growth, negative for
decay, and zero for an oscillation of constant size. A mass on a spring with a viscous
damper (a dashpot) behaves like this, with $g < 0$.

How large is a growth rate? Over a time $\tau$, the amplitude changes by the factor
$e^{g\tau}$, which is close to $1 + g\tau$ when $g\tau$ is small:

- **Per unit of time:** $g = -0.01$ per second shrinks the amplitude by about 1 % per
  second.
- **Per period** ($\tau = 1/f$): the factor is $e^{g/f}$. With $g = -0.01$ per second,
  this is about 1 % per cycle at $f = 1$ Hz, but only 0.1 % per cycle at $f = 10$ Hz.
- **Halving or doubling time:** the amplitude halves (for $g < 0$) or doubles (for
  $g > 0$) within the time $\ln 2 / \lvert g\rvert \approx 0.69 / \lvert g\rvert$, here
  69 seconds.

In the example, DMD found the growth rate $g = -0.0084$ per second for the 2.5 Hz wave.
Per period, this is the factor $e^{-0.0084/2.5} = 0.997$: the wave shrinks by less than
0.4 % per cycle, so it practically keeps its size, as it should. The small negative value
comes from the noise; without noise, DMD gives zero up to rounding errors.


## Sampling

FluidModes works with **snapshots** taken at evenly spaced times: the saved time steps
of a simulation, the frames of a camera, or the readings of a probe. The time between
two snapshots is the **time step** $\Delta t$; for a simulation, this is the time
between two saved snapshots, not the time step of the solver. The number of snapshots is
$n_t$, and $1/\Delta t$ is the **sampling rate**, for example 30 frames per second for a
camera, or 16 snapshots per second in the example.

**The Nyquist frequency.** To see an oscillation, more than two snapshots per period are
needed. With only one snapshot per period, every snapshot catches the same point of the
cycle, and the oscillation looks constant; with exactly two, the snapshots can fall on
the zeros of a sine and show nothing. Snapshots with the time step $\Delta t$ can
therefore only represent frequencies below the **Nyquist frequency**

```math
f_\mathrm{Nyquist} = \frac{1}{2\,\Delta t} ,
```

8 Hz in the example, which is why its SPOD spectrum ends at 8 Hz.

**Aliasing.** An oscillation faster than the Nyquist frequency does not disappear from
the snapshots: it shows up as a slower one. For example, a flag that flaps at 20 Hz,
filmed at 30 frames per second (Nyquist frequency 15 Hz), appears to flap at 10 Hz. In
the figure, the frames of the 20 Hz flapping lie exactly on the dashed 10 Hz curve:

![A 20 Hz oscillation filmed at 30 frames per second looks like a 10 Hz oscillation](figures/basics/aliasing.png)

Many oscillations pass through these frames, at 10, 20, 40, 50 Hz, and so on; an
analysis reports the one below the Nyquist frequency. In general, a frequency appears at
its distance from the nearest multiple of the sampling rate: 20 Hz at $30 - 20 = 10$ Hz,
and 50 Hz at $60 - 50 = 10$ Hz. In complex form, 20 Hz even appears at
$20 - 30 = -10$ Hz, turning the other way, which is why the wheels of a car in a film
can seem to turn backwards.

No analysis can undo aliasing, because the snapshots of the two oscillations are
identical. Record fast enough, or, for probe signals, filter out faster oscillations
before sampling (with an *anti-aliasing filter*).

**How fast to record.** Every oscillation in the flow that is faster than the Nyquist
frequency must be weak, even if it does not interest you: otherwise it appears at a
false, lower frequency and spoils the results. So the fastest *strong* oscillation sets
the sampling rate. Estimate it beforehand, for example from a Strouhal number (the
dimensionless frequency $fD/U$ of vortex shedding behind a cylinder of diameter $D$ in a
flow of speed $U$: about 0.2 over a wide range of Reynolds numbers, and about 0.16 at the
Reynolds number 100 of the cylinder example on page 3), or make a short test recording
at a higher rate. As a starting point, record about 5 to 10 snapshots per period of the
fastest oscillation that matters. That is more than the two that the Nyquist frequency
requires, so that at least the first harmonic of the oscillation, at twice its
frequency, also lies below the Nyquist frequency, and so that an oscillation somewhat
faster than expected is not aliased. For example, vortex shedding at 5 Hz needs 25 to
50 snapshots per second. The example records 6.4 snapshots per period of its faster
wave, at 2.5 Hz.

**How long to record.** The record should contain many periods of the slowest
oscillation that matters, for two reasons:

- **Frequency resolution:** two oscillations whose frequencies differ by $\delta f$
  drift one full cycle out of step only after the time $1/\delta f$; in a shorter
  record, they look almost the same. A record of length $T_\mathrm{record} = n_t\,\Delta t$
  can therefore only tell apart frequencies that differ by about $1/T_\mathrm{record}$
  or more. For example, the 20-second record of the example separates frequencies about
  0.05 Hz apart. SPOD splits the record into shorter blocks, so its resolution is one
  over the length of a block: 0.25 Hz for the 4-second blocks of the example. This limits
  how well two close frequencies can be told apart, not how precisely a single clean
  frequency can be found: DMD finds the 2.5 Hz wave of the example at 2.5005 Hz.
- **Averaging:** in turbulent or noisy flows, every period looks a little different, and
  results become reliable only as averages over many periods.

As a starting point, record at least 10 periods of the slowest oscillation that matters;
the frequency resolution is then a tenth of its frequency. Turbulent flows need many
more: SPOD averages over a few tens of blocks of several periods each
([page 5](5_spod.md#choosing-the-block-size)), typically hundreds of periods.


## Key terms

The terms used throughout this guide, for reference; some are explained only on the
following pages.

| Term | Meaning |
|------|---------|
| **Snapshot** | The state of the flow at one instant, for example a velocity field or a camera frame. |
| **Degree of freedom** | One number in a snapshot: a probe reading, the value at a grid point, one velocity component at a grid point, or a pixel. A snapshot has $n_\mathrm{dof}$ of them. |
| **Snapshot matrix** | All $n_t$ snapshots side by side as columns: $n_\mathrm{dof}$ rows, $n_t$ columns. (In a CSV file, each snapshot is a row.) |
| **Mean and fluctuations** | The mean is the average of all snapshots at each point; the fluctuations are the snapshots minus the mean. |
| **Mode** | A fixed spatial pattern that a method extracts from the data. |
| **Temporal coefficient** | How strongly a POD mode is present at each instant. |
| **Energy** | The sum of the squares of the data, usually of the fluctuations; SPOD uses its time average. See [Energy](#energy). |
| **Rank** | The number of modes kept. Fewer modes give a simpler description, which leaves out weak patterns and noise. |
| **Frequency and growth rate** | How fast a structure oscillates, and how fast it grows (positive) or decays (negative). In DMD, frequencies come in pairs $+f$ and $-f$. |
| **DMD eigenvalue** | A complex number per DMD mode: its distance from zero gives the growth or decay per time step, its angle the frequency. |
| **SPOD eigenvalue** | The average energy of an SPOD mode at one frequency. For a single oscillation at one of the frequencies that SPOD resolves, the peak value is its time-averaged energy; between two of them, the peak is lower and shared with the neighbouring frequency. |
| **Spectrum** | A quantity, such as energy, plotted against frequency. (POD's energy spectrum is plotted against the mode number instead.) |
| **Block** | A piece of the record that SPOD analyzes; SPOD averages over all blocks. |
| **Nyquist frequency** | $1/(2\Delta t)$ for the time step $\Delta t$: snapshots can only represent oscillations below it, and faster ones appear at false, lower frequencies (see [Sampling](#sampling)). |
| **Statistically stationary** | A flow whose statistics (mean, fluctuation level, spectra) do not change over the record. |

**Next: [3. POD](3_pod.md)**
