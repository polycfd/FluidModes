"""Draw the four illustrations of docs/2_basics.md into this folder.

Run from anywhere: python docs/figures/basics/make_figures.py
"""

from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

HERE = Path(__file__).resolve().parent


def oscillation() -> None:
    """s(t) = A cos(2 pi f t + theta) with its amplitude, period, and phase shift."""
    amplitude, frequency, phase = 1.5, 0.5, np.pi / 3
    t = np.linspace(0.0, 6.0, 601)
    figure, axis = plt.subplots(figsize=(6.4, 3.4), layout="constrained")
    axis.axhline(0.0, color="0.7", linewidth=0.8)
    axis.plot(t, amplitude * np.cos(2 * np.pi * frequency * t), "--", color="0.6", label=r"the same with $\theta = 0$")
    axis.plot(t, amplitude * np.cos(2 * np.pi * frequency * t + phase), color="C0", label=r"$s(t) = A\cos(2\pi f t + \theta)$")
    crest = (1.0 - phase / (2 * np.pi)) / frequency  # first maximum of s(t)
    axis.annotate("", xy=(crest, amplitude), xytext=(crest, 0.0), arrowprops={"arrowstyle": "<->"})
    axis.text(crest + 0.08, 0.5 * amplitude, "amplitude $A$", va="center")
    axis.annotate(
        "", xy=(crest + 1 / frequency, amplitude + 0.3), xytext=(crest, amplitude + 0.3),
        arrowprops={"arrowstyle": "<->"},
    )
    axis.text(crest + 0.5 / frequency, amplitude + 0.4, "period $T = 1/f$", ha="center")
    shift = phase / (2 * np.pi * frequency)
    axis.annotate(
        "", xy=(crest, -amplitude - 0.3), xytext=(crest + shift, -amplitude - 0.3),
        arrowprops={"arrowstyle": "->", "color": "C1"},
    )
    axis.text(crest + shift + 0.1, -amplitude - 0.3, r"shift $\theta/(2\pi f)$", color="C1", va="center")
    axis.set(xlabel="time $t$", ylabel="$s(t)$", ylim=(-2.2, 2.4))
    axis.legend(loc="lower right", fontsize="small")
    figure.savefig(HERE / "oscillation.png", dpi=150)
    plt.close(figure)


def waves() -> None:
    """A travelling and a standing wave at four instants, an eighth of a period apart."""
    x = np.linspace(0.0, 4 * np.pi, 400)
    instants = (0.0, 0.125, 0.25, 0.375)  # t / T
    figure, axes = plt.subplots(2, 1, figsize=(6.4, 4.8), sharex=True, layout="constrained")
    for axis in axes:
        axis.axhline(0.0, color="0.7", linewidth=0.8)
    for fraction in instants:
        label = {0.0: "$t = 0$", 0.125: "$t = T/8$", 0.25: "$t = T/4$", 0.375: "$t = 3T/8$"}[fraction]
        axes[0].plot(x, np.sin(x - 2 * np.pi * fraction), label=label)
        axes[1].plot(x, np.sin(x) * np.cos(2 * np.pi * fraction), label=label)
    axes[0].set_title(r"travelling wave $\sin(\kappa x - 2\pi f t)$: the pattern moves")
    axes[1].set_title(r"standing wave $\sin(\kappa x)\cos(2\pi f t)$: the zeros stay, the strength changes")
    for axis in axes:
        axis.set(ylim=(-1.3, 1.3))
        axis.legend(loc="upper right", fontsize="small")
    axes[1].set_xlabel(r"position $\kappa x$ (one wavelength is $2\pi$)")
    axes[1].set_xticks(np.arange(0.0, 4 * np.pi + 0.1, np.pi), ["0", r"$\pi$", r"$2\pi$", r"$3\pi$", r"$4\pi$"])
    figure.savefig(HERE / "waves.png", dpi=150)
    plt.close(figure)


def unit_circle() -> None:
    """Two points turning in opposite directions; their sum is real."""
    angle = np.deg2rad(50.0)
    circle = np.linspace(0.0, 2 * np.pi, 400)
    figure, axis = plt.subplots(figsize=(5.6, 4.0))
    axis.plot(np.cos(circle), np.sin(circle), color="0.6", linewidth=0.8)
    axis.axhline(0.0, color="0.7", linewidth=0.8)
    axis.axvline(0.0, color="0.7", linewidth=0.8)
    labels = ((1, "C0", "$e^{+i\\alpha}$\nturns anticlockwise ($+f$)"), (-1, "C1", "$e^{-i\\alpha}$\nturns clockwise ($-f$)"))
    for sign, colour, text in labels:
        point = (np.cos(angle), sign * np.sin(angle))
        axis.annotate("", xy=point, xytext=(0.0, 0.0), arrowprops={"arrowstyle": "->", "color": colour, "linewidth": 1.5})
        axis.text(point[0] + 0.08, point[1] + 0.12 * sign, text, color=colour, va="center")
        # The direction of turning, along the circle just beyond the arrow tip.
        start, end = sign * (angle + 0.15), sign * (angle + 0.75)
        axis.annotate(
            "", xy=(1.1 * np.cos(end), 1.1 * np.sin(end)), xytext=(1.1 * np.cos(start), 1.1 * np.sin(start)),
            arrowprops={"arrowstyle": "->", "color": colour, "connectionstyle": f"arc3,rad={0.25 * sign}"},
        )
        # The other arrow, moved to this arrow's tip (tip to tail): the vertical parts cancel.
        other_colour = "C1" if colour == "C0" else "C0"
        axis.plot([point[0], 2 * np.cos(angle)], [point[1], 0.0], ":", color=other_colour, linewidth=1.2)
    axis.annotate("", xy=(2 * np.cos(angle), 0.0), xytext=(0.0, 0.0), arrowprops={"arrowstyle": "->", "color": "C2", "linewidth": 2.0})
    axis.text(2 * np.cos(angle) + 0.08, 0.0, r"sum $= 2\cos\alpha$", color="C2", va="center")
    axis.text(0.28, 0.12, r"$\alpha$")
    axis.text(0.28, -0.12, r"$-\alpha$", va="top")
    axis.set(xlim=(-1.2, 2.5), ylim=(-1.3, 1.3), aspect="equal", xlabel="real part", ylabel="imaginary part")
    figure.savefig(HERE / "unit_circle.png", dpi=150, bbox_inches="tight")
    plt.close(figure)


def aliasing() -> None:
    """A 20 Hz oscillation filmed at 30 frames per second looks like a 10 Hz oscillation."""
    t = np.linspace(0.0, 0.3, 1201)
    frames = np.arange(10) / 30.0
    figure, axis = plt.subplots(figsize=(6.4, 3.2), layout="constrained")
    axis.plot(t, np.cos(2 * np.pi * 20.0 * t), color="C0", linewidth=0.8, label="the flag: 20 Hz")
    axis.plot(t, np.cos(2 * np.pi * 10.0 * t), "--", color="C1", label="what the frames show: 10 Hz")
    axis.plot(frames, np.cos(2 * np.pi * 20.0 * frames), "o", color="k", label="frames at 30 per second")
    axis.set(xlabel="time (s)", ylabel="deflection of the flag", ylim=(-1.3, 1.9))
    axis.legend(loc="upper center", ncol=3, fontsize="small")
    figure.savefig(HERE / "aliasing.png", dpi=150)
    plt.close(figure)


if __name__ == "__main__":
    oscillation()
    waves()
    unit_circle()
    aliasing()
