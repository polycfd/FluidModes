# Basics: oscillations, waves, and sampling

All three methods in FluidModes describe a flow in the same way: as a sum of **fixed
spatial patterns**, called **modes**, each multiplied by a **strength that changes in
time**:

```math
\text{snapshot at time } t \;\approx\; a_1(t)\,\phi_1 + a_2(t)\,\phi_2 + a_3(t)\,\phi_3 + \dots
```

Here $\phi_k$ is a mode and $a_k(t)$ its strength. (When the mean of the snapshots is
subtracted first, as POD and SPOD do by default, the sum describes the snapshot minus
the mean.) The methods differ in how they choose the modes and in how the strengths may
change: in [POD](pod.md), the modes are ranked by their energy; in [DMD](dmd.md) and
[SPOD](spod.md), the strength of each mode oscillates at a single frequency, and in DMD
it may also grow or decay. (Engineers who know
*modal analysis* from structural mechanics, where it finds the vibration modes of a
structure, will recognize the idea; here, the modes are found from measured or simulated
data.)

This page explains the ideas behind this description: oscillations and waves, the
complex numbers used to describe them, how fast and how long to record a flow, and what
*energy* means. Read it after [Getting started](getting-started.md) and before the
method pages.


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
(Its square root, $A/\sqrt{2}$, is the root-mean-square or RMS value.) This value
returns in the section on [energy](#energy).

Measured and simulated signals are sums of many such oscillations, with different
frequencies, amplitudes, and phases, often together with noise.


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
  cylinder sheds into its wake move like this.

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

*Where this matters:* [mode pairs in POD](pod.md#mode-pairs), and
[standing oscillations in DMD](dmd.md#good-to-know).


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
imaginary part. This is why [DMD](dmd.md) gives its oscillating modes in pairs with the
frequencies $+f$ and $-f$, which together describe one real oscillation, and why
[SPOD](spod.md) gives only frequencies $f \ge 0$ and adds what it finds at $-f$ to what
it finds at $+f$. The sign of a DMD frequency says nothing about the direction in which
a wave travels: both members of a pair describe the same wave.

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

**4. The phase is arbitrary.** Multiplying $\phi$ by $e^{i\theta}$ gives
$\mathrm{Re}\{\phi\,e^{i(2\pi f t + \theta)}\}$: the same oscillation, only started at
a different point of its cycle. Nothing in the data marks which instant of the cycle is
the start, so a method picks one, and a complex mode is only fixed up to such a factor.
(In DMD, the amplitude of the mode then takes the opposite factor, so the reconstructed
flow is the same.) Two runs or two programs can therefore give real and imaginary parts
that look different, for example swapped or with opposite signs. Only the oscillating
structure as a whole has a meaning, not the way it is split into the two parts.

*Where this matters:* [pairs of DMD modes](dmd.md#pairs-of-modes),
[DMD mode plots](dmd.md#mode-plots), and [SPOD modes](spod.md#modes).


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

*Where this matters:* [growth rates in DMD](dmd.md#from-eigenvalues-to-frequencies-and-growth-rates).


## Sampling

FluidModes works with **snapshots** taken at evenly spaced times: the saved time steps
of a simulation, the frames of a camera, or the readings of a probe. The time between
two snapshots is the **time step** $\Delta t$; for a simulation, this is the time
between two saved snapshots, not the time step of the solver. The number of snapshots is
$n_t$, and $1/\Delta t$ is the **sampling rate**, for example 30 frames per second for a
camera.

**The Nyquist frequency.** To see an oscillation, more than two snapshots per period are
needed. With only one snapshot per period, every snapshot catches the same point of the
cycle, and the oscillation looks constant; with exactly two, the snapshots can fall on
the zeros of a sine and show nothing. Snapshots with the time step $\Delta t$ can
therefore only represent frequencies below the **Nyquist frequency**

```math
f_\mathrm{Nyquist} = \frac{1}{2\,\Delta t} .
```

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
the sampling rate. Estimate it beforehand, for example from a Strouhal number, or make a
short test recording at a higher rate. A common rule of thumb is to record about 5 to 10
snapshots per period of the fastest oscillation that matters. For example, vortex
shedding at 5 Hz needs 25 to 50 snapshots per second. (The
[first example](getting-started.md#a-first-example) records 6.4 snapshots per period of
its faster wave, at 2.5 Hz.)

**How long to record.** The record should contain many periods of the slowest
oscillation that matters, for two reasons:

- **Frequency resolution:** two oscillations whose frequencies differ by $\delta f$
  drift one full cycle out of step only after the time $1/\delta f$; in a shorter
  record, they look almost the same. A record of length $T_\mathrm{record} = n_t\,\Delta t$
  can therefore only tell apart frequencies that differ by about $1/T_\mathrm{record}$
  or more. For example, the 20-second record of the first example separates frequencies
  about 0.05 Hz apart. SPOD splits the record into shorter blocks, so its resolution is
  one over the length of a block: 0.25 Hz for the 4-second blocks of the first example.
  This limits how well two close frequencies can be told apart, not how precisely a
  single clean frequency can be found: DMD finds the 2.5 Hz wave of the first example
  at 2.5005 Hz.
- **Averaging:** in turbulent or noisy flows, every period looks a little different, and
  results become reliable only as averages over many periods.

As a rule of thumb, record at least 10 periods of the slowest oscillation that matters;
for turbulent flows, typically hundreds.

*Where this matters:* [evenly spaced snapshots](preparing-your-data.md#evenly-spaced-snapshots),
[the time step of videos](preparing-your-data.md#the-time-step),
[DMD frequencies](dmd.md#from-eigenvalues-to-frequencies-and-growth-rates), and
[SPOD blocks](spod.md#blocks-and-overlap).


## Energy

Most flows have a **mean**, the average over all snapshots at each point, and
**fluctuations**, the snapshots minus the mean. In modal analysis, **energy** means a
sum of squares of the data, usually of the fluctuations, over all *degrees of freedom*:
the numbers in a snapshot, such as probe readings, values at grid points, or pixels. It
has the units of the squared data, for example m²/s² for velocities. For velocity
components on a uniform grid and a fluid of constant density, it is proportional to the
kinetic energy of the fluctuations, hence the name; for pressure or brightness data,
*energy* is just the name of this sum of squares. FluidModes uses two versions of it:

- [POD](pod.md#energy) sums the squares over all degrees of freedom and **all
  snapshots**. The **energy fraction** of a POD mode is its share of this sum. This sum
  grows with the length of the record.
- [SPOD](spod.md#eigenvalue-scaling) uses the **time-averaged** energy: the same sum
  divided by the number of snapshots $n_t$, that is, the mean square of the
  fluctuations, summed over all degrees of freedom. It does not grow with the length of
  the record, so it can be compared between records. SPOD splits it over the
  frequencies; energy plotted against frequency is called a **spectrum**.

For a single oscillation of amplitude $A$ at one point, the time-averaged energy is the
mean square $A^2/2$ from the first section. In the first example, the wave of amplitude
1 at 64 probes therefore has the time-averaged energy $64 \times \tfrac{1}{2} = 32$, the
height of the 1 Hz peak in its SPOD spectrum.
