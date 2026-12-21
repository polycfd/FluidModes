"""Command-line interface for FluidModes."""

from __future__ import annotations

import argparse
import dataclasses
from collections.abc import Sequence
from pathlib import Path

import matplotlib
import numpy as np

# Must precede any import of matplotlib.pyplot; plot modules are lazy-imported
# inside _write_*_output so this call fires first from cli.py's module level.
matplotlib.use("Agg")

from fluidmodes import __version__
from fluidmodes.dmd import DMDResult, compute_dmd
from fluidmodes.images import read_png_sequence
from fluidmodes.npz import read_npz
from fluidmodes.pod import PODResult, compute_pod
from fluidmodes.snapshots import SnapshotData
from fluidmodes.spod import SPODResult, compute_spod, nearest_frequency_index
from fluidmodes.tabular import read_csv, read_txt

# Coordinate columns label the rows of a CSV file: the time column of coefficients.csv and the
# frequency column of SPOD's eigenvalues.csv. They are written with 15 significant digits, so every
# value given with up to 15 significant digits is read back unchanged and no round-off digits
# appear (for example, 3 * 0.1 is written as 0.3). Computed results follow --digits.
COORDINATE_FORMAT = "%.15g"

FIGURES_HELP = (
    "Directory for the plots (default: OUTPUT/figures). It may already exist; the run stops "
    "before the analysis if one of its plots is already there."
)


def build_parser() -> argparse.ArgumentParser:
    """Create the FluidModes argument parser."""
    parser = argparse.ArgumentParser(
        prog="fluidmodes",
        description="FluidModes is a modal-analysis post-processing tool for fluid-mechanics data.",
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")

    subparsers = parser.add_subparsers(dest="command", required=True)
    pod_parser = subparsers.add_parser("pod", help="Run POD analysis.")
    pod_parser.add_argument("inputs", nargs="+", type=Path, help="One CSV/TXT/NPZ file or PNG frames.")
    pod_parser.add_argument("--rank", type=int, help="Number of POD modes to retain.")
    pod_parser.add_argument("--dt", type=float, help="Frame time step, required for PNG input.")
    pod_parser.add_argument(
        "--grid-shape",
        nargs=2,
        type=int,
        metavar=("NY", "NX"),
        help=(
            "Grid size of the fields in a CSV/TXT table or an NPZ file: NY rows of NX points, "
            "written row by row. Modes are then plotted as images, with row 0 at the top. NPZ "
            "snapshots of shape (n_t, NY, NX) carry their grid."
        ),
    )
    mean_group = pod_parser.add_mutually_exclusive_group()
    mean_group.add_argument(
        "--subtract-mean",
        dest="subtract_mean",
        action="store_true",
        help="Subtract the temporal mean before POD (default).",
    )
    mean_group.add_argument(
        "--no-subtract-mean",
        dest="subtract_mean",
        action="store_false",
        help="Analyze the input snapshots without temporal mean subtraction.",
    )
    pod_parser.set_defaults(subtract_mean=True, handler=_run_pod, plot_paths=_pod_plot_paths)
    pod_parser.add_argument(
        "--output", type=Path, default=Path("pod_output"), help="New output directory (default: pod_output)."
    )
    pod_parser.add_argument("--figures", type=Path, metavar="DIR", help=FIGURES_HELP)
    pod_parser.add_argument(
        "--digits",
        type=int,
        default=8,
        help="Significant digits of computed results in CSV files (1 to 17; default: 8).",
    )
    pod_parser.add_argument(
        "--plot-modes", nargs="+", type=int, metavar="MODE", help="One-based mode numbers to plot."
    )
    pod_parser.add_argument(
        "--plot-coefficients",
        nargs="+",
        type=int,
        metavar="MODE",
        help="One-based coefficient numbers to plot.",
    )

    dmd_parser = subparsers.add_parser("dmd", help="Run standard exact DMD analysis.")
    dmd_parser.add_argument("inputs", nargs="+", type=Path, help="One CSV/TXT/NPZ file or PNG frames.")
    dmd_parser.add_argument("--rank", type=int, help="SVD truncation rank for exact DMD.")
    dmd_parser.add_argument("--dt", type=float, help="Frame time step, required for PNG input.")
    dmd_parser.add_argument(
        "--grid-shape",
        nargs=2,
        type=int,
        metavar=("NY", "NX"),
        help=(
            "Grid size of the fields in a CSV/TXT table or an NPZ file: NY rows of NX points, "
            "written row by row. Modes are then plotted as images, with row 0 at the top. NPZ "
            "snapshots of shape (n_t, NY, NX) carry their grid."
        ),
    )
    dmd_parser.add_argument(
        "--subtract-mean",
        action="store_true",
        help="Subtract the temporal mean before DMD (disabled by default).",
    )
    dmd_parser.add_argument(
        "--output", type=Path, default=Path("dmd_output"), help="New output directory (default: dmd_output)."
    )
    dmd_parser.add_argument("--figures", type=Path, metavar="DIR", help=FIGURES_HELP)
    dmd_parser.add_argument(
        "--digits",
        type=int,
        default=8,
        help="Significant digits of computed results in CSV files (1 to 17; default: 8).",
    )
    dmd_parser.add_argument(
        "--plot-modes", nargs="+", type=int, metavar="MODE", help="One-based mode numbers to plot."
    )
    dmd_parser.set_defaults(handler=_run_dmd, plot_paths=_dmd_plot_paths)

    spod_parser = subparsers.add_parser("spod", help="Run standard batch SPOD analysis.")
    spod_parser.add_argument("inputs", nargs="+", type=Path, help="One CSV/TXT/NPZ file or PNG frames.")
    spod_parser.add_argument(
        "--block-size", required=True, type=int, help="Snapshots per SPOD block (even, at least 4)."
    )
    spod_parser.add_argument(
        "--overlap",
        type=float,
        default=0.5,
        help="Fractional block overlap from 0 to less than 1 (default: 0.5).",
    )
    spod_parser.add_argument(
        "--modes", type=int, default=1, help="Leading SPOD spatial modes saved at each frequency (default: 1)."
    )
    spod_parser.add_argument("--dt", type=float, help="Frame time step, required for PNG input.")
    spod_parser.add_argument(
        "--grid-shape",
        nargs=2,
        type=int,
        metavar=("NY", "NX"),
        help=(
            "Grid size of the fields in a CSV/TXT table or an NPZ file: NY rows of NX points, "
            "written row by row. Modes are then plotted as images, with row 0 at the top. NPZ "
            "snapshots of shape (n_t, NY, NX) carry their grid."
        ),
    )
    spod_parser.add_argument(
        "--no-subtract-mean",
        dest="subtract_mean",
        action="store_false",
        help="Analyze snapshots without long-time temporal mean subtraction.",
    )
    spod_parser.add_argument(
        "--output", type=Path, default=Path("spod_output"), help="New output directory (default: spod_output)."
    )
    spod_parser.add_argument("--figures", type=Path, metavar="DIR", help=FIGURES_HELP)
    spod_parser.add_argument(
        "--digits",
        type=int,
        default=8,
        help="Significant digits of computed results in CSV files (1 to 17; default: 8).",
    )
    spod_parser.add_argument(
        "--plot-frequency",
        action="append",
        type=float,
        metavar="FREQUENCY",
        help="Plot modes at the nearest resolved frequency bin; may be repeated.",
    )
    spod_parser.add_argument(
        "--plot-modes", nargs="+", type=int, metavar="MODE", help="One-based saved mode numbers to plot."
    )
    spod_parser.set_defaults(subtract_mean=True, handler=_run_spod, plot_paths=_spod_plot_paths)

    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Run the FluidModes command-line interface."""
    parser = build_parser()
    args = parser.parse_args(argv)
    # Refuse existing results, plots that would be overwritten, and invalid output settings
    # before the input is read.
    if args.output.exists():
        parser.error(f"output directory already exists: {args.output}")
    if args.figures is None:
        args.figures = args.output / "figures"
    if args.figures.exists() and not args.figures.is_dir():
        parser.error(f"figures path exists and is not a directory: {args.figures}")
    for path in args.plot_paths(args).values():
        if path.exists():
            parser.error(f"plot already exists: {path}")
    # 17 significant digits are enough to read every double back unchanged.
    if not 1 <= args.digits <= 17:
        parser.error(f"--digits must be between 1 and 17, but {args.digits} was given.")
    if args.grid_shape is not None and min(args.grid_shape) < 1:
        n_y, n_x = args.grid_shape
        parser.error(f"--grid-shape needs two positive integers, but {n_y} {n_x} was given.")
    return args.handler(args, parser)


def _run_pod(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    data = _read_input(args, parser, "POD")
    try:
        result = compute_pod(data, rank=args.rank, subtract_mean=args.subtract_mean)
    except ValueError as error:
        parser.error(str(error))

    _validate_plot_modes(args.plot_modes, result.rank, parser)
    _validate_plot_modes(args.plot_coefficients, result.rank, parser)
    _create_output_directories(args, parser)
    _write_pod_output(
        result, args.output, args.plot_paths(args), args.plot_modes, args.plot_coefficients, args.digits
    )

    print(f"DOFs: {result.modes.shape[0]}")
    print(f"Snapshots: {result.time.size}")
    print(f"Retained rank: {result.rank}")
    print(f"Temporal mean subtracted: {'yes' if result.mean is not None else 'no'}")
    print(f"Retained energy fraction: {np.sum(result.energy_fractions):.6g}")
    print(f"Output directory: {args.output}")
    print(f"Figures directory: {args.figures}")
    return 0


def _run_dmd(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    data = _read_input(args, parser, "DMD")
    try:
        result = compute_dmd(data, rank=args.rank, subtract_mean=args.subtract_mean)
    except ValueError as error:
        parser.error(str(error))

    _validate_plot_modes(args.plot_modes, result.rank, parser)
    _create_output_directories(args, parser)
    _write_dmd_output(result, args.output, args.plot_paths(args), args.plot_modes, args.digits)

    print(f"DOFs: {result.modes.shape[0]}")
    print(f"Snapshots: {result.time.size}")
    print(f"Retained DMD modes: {result.rank}")
    print(f"Time step: {result.time_step:.6g}")
    print(f"Temporal mean subtracted: {'yes' if result.mean is not None else 'no'}")
    print(f"Output directory: {args.output}")
    print(f"Figures directory: {args.figures}")
    return 0


def _run_spod(args: argparse.Namespace, parser: argparse.ArgumentParser) -> int:
    data = _read_input(args, parser, "SPOD")
    if args.plot_modes is not None and args.plot_frequency is None:
        parser.error("--plot-modes requires at least one --plot-frequency.")
    try:
        result = compute_spod(
            data,
            block_size=args.block_size,
            overlap=args.overlap,
            modes=args.modes,
            subtract_mean=args.subtract_mean,
        )
    except ValueError as error:
        parser.error(str(error))

    _validate_plot_modes(args.plot_modes, result.modes.shape[2], parser)
    if args.plot_frequency is not None and not np.isfinite(args.plot_frequency).all():
        parser.error("requested SPOD plot frequencies must be finite.")
    # Modes without energy are stored as NaN; refuse to plot them before writing any output.
    undefined = np.isnan(result.modes).any(axis=1)
    for frequency in args.plot_frequency or ():
        frequency_index = nearest_frequency_index(result.frequencies, frequency)
        for mode_number in args.plot_modes or (1,):
            if undefined[frequency_index, mode_number - 1]:
                parser.error(
                    f"SPOD mode {mode_number} has zero energy at frequency "
                    f"{result.frequencies[frequency_index]:.6g} (nearest to {frequency:.6g}); "
                    "its shape is undefined and cannot be plotted."
                )
    _create_output_directories(args, parser)
    _write_spod_output(
        result, args.output, args.plot_paths(args), args.plot_frequency, args.plot_modes, args.digits
    )

    print(f"DOFs: {result.modes.shape[1]}")
    print(f"Snapshots: {data.t.size}")
    print(f"Time step: {result.time_step:.6g}")
    print(f"Block size: {result.block_size}")
    print(f"Overlap fraction: {result.overlap:.6g}")
    print(f"Blocks: {result.n_blocks}")
    print(f"Frequency resolution: {1.0 / (result.block_size * result.time_step):.6g}")
    print(f"Frequencies: {result.frequencies.size}")
    print(f"Spatial modes saved per frequency: {result.modes.shape[2]}")
    for mode_number, count in enumerate(undefined.sum(axis=0), start=1):
        if count:
            print(
                f"Zero-energy mode {mode_number} (saved as NaN): "
                f"{count} of {result.frequencies.size} frequencies"
            )
    print(f"Long-time mean subtracted: {'yes' if result.mean is not None else 'no'}")
    print(f"Output directory: {args.output}")
    print(f"Figures directory: {args.figures}")
    return 0


def _create_output_directories(args: argparse.Namespace, parser: argparse.ArgumentParser) -> None:
    """Create the output directory and the figures directory.

    main() checked the absence of the output directory before the analysis; the figures
    directory may already exist.
    """
    try:
        args.output.mkdir(parents=True)
    except FileExistsError:
        # Created by another program while the analysis was running.
        parser.error(f"output directory already exists: {args.output}")
    try:
        args.figures.mkdir(parents=True, exist_ok=True)
    except OSError as error:
        # Nothing is written yet: removing the empty output directory lets the run be repeated.
        args.output.rmdir()
        parser.error(f"cannot create figures directory {args.figures}: {error.strerror}")


def _read_input(args: argparse.Namespace, parser: argparse.ArgumentParser, analysis_name: str):
    suffixes = {path.suffix.lower() for path in args.inputs}
    try:
        if suffixes == {".csv"}:
            if len(args.inputs) != 1:
                parser.error(f"{analysis_name} CSV input requires exactly one file.")
            if args.dt is not None:
                parser.error("--dt is only valid for PNG input.")
            return _with_grid_shape(
                read_csv(args.inputs[0]), args.grid_shape, parser, "the table has {} data columns"
            )
        if suffixes == {".txt"}:
            if len(args.inputs) != 1:
                parser.error(f"{analysis_name} TXT input requires exactly one file.")
            if args.dt is not None:
                parser.error("--dt is only valid for PNG input.")
            return _with_grid_shape(
                read_txt(args.inputs[0]), args.grid_shape, parser, "the table has {} data columns"
            )
        if suffixes == {".npz"}:
            if len(args.inputs) != 1:
                parser.error(f"{analysis_name} NPZ input requires exactly one file.")
            if args.dt is not None:
                parser.error("--dt is only valid for PNG input.")
            return _with_grid_shape(
                read_npz(args.inputs[0]), args.grid_shape, parser, "each NPZ snapshot has {} values"
            )
        if suffixes == {".png"}:
            if args.dt is None:
                parser.error(f"PNG {analysis_name} input requires --dt.")
            if args.grid_shape is not None:
                parser.error("--grid-shape is only valid for CSV/TXT/NPZ input; PNG frames carry their own size.")
            return read_png_sequence(args.inputs, dt=args.dt)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    parser.error(f"{analysis_name} input must be one CSV/TXT/NPZ file or only PNG frames.")


def _with_grid_shape(
    data: SnapshotData, grid_shape: list[int] | None, parser: argparse.ArgumentParser, size_text: str
) -> SnapshotData:
    """Attach the grid size given with --grid-shape, so that modes are plotted as images.

    Tables and NPZ snapshots of shape (n_t, n_dof) have no grid of their own. NPZ fields of shape
    (n_t, NY, NX) carry theirs, which --grid-shape may only repeat. NPZ fields with more axes may
    be drawn on any grid with the same number of points, for example two velocity components
    stacked as (2, NY, NX) on the grid 2·NY NX, one above the other. ``size_text`` describes the
    number of values per snapshot, inserted at ``{}``.
    """
    if grid_shape is None:
        return data
    n_y, n_x = grid_shape
    if data.spatial_shape is not None and len(data.spatial_shape) == 2:
        if (n_y, n_x) != data.spatial_shape:
            file_y, file_x = data.spatial_shape
            parser.error(
                f"--grid-shape {n_y} {n_x} does not match the {file_y} x {file_x} fields of the NPZ "
                "file, which carries its own grid; omit --grid-shape."
            )
        return data
    n_values = data.X.shape[0]
    if n_y * n_x != n_values:
        parser.error(
            f"--grid-shape {n_y} {n_x} gives {n_y * n_x} grid points, but {size_text.format(n_values)}."
        )
    return dataclasses.replace(data, spatial_shape=(n_y, n_x))


def _validate_plot_modes(
    mode_numbers: list[int] | None, rank: int, parser: argparse.ArgumentParser
) -> None:
    if mode_numbers is not None and any(number < 1 or number > rank for number in mode_numbers):
        parser.error(f"requested mode numbers must be between 1 and {rank}.")


# The paths of a run's plots follow from its options alone, so main() can refuse to overwrite a
# plot before the analysis. The writers take the paths from the same functions.


def _pod_plot_paths(args: argparse.Namespace) -> dict[str, Path]:
    """Return the paths of the plots a POD run writes, by plot name."""
    names = [
        "energy",
        *(f"mode_{number}" for number in args.plot_modes or ()),
        *(f"coefficient_{number}" for number in args.plot_coefficients or ()),
    ]
    return {name: args.figures / f"pod_{name}.png" for name in names}


def _dmd_plot_paths(args: argparse.Namespace) -> dict[str, Path]:
    """Return the paths of the plots a DMD run writes, by plot name."""
    names = ["eigenvalues", *(f"mode_{number}" for number in args.plot_modes or ())]
    return {name: args.figures / f"dmd_{name}.png" for name in names}


def _spod_plot_paths(args: argparse.Namespace) -> dict[str, Path]:
    """Return the paths of the plots an SPOD run writes, by plot name."""
    names = ["spectrum"]
    for frequency_index in range(1, len(args.plot_frequency or ()) + 1):
        names += [f"mode_{number}_frequency_{frequency_index}" for number in args.plot_modes or (1,)]
    return {name: args.figures / f"spod_{name}.png" for name in names}


def _write_pod_output(
    result: PODResult,
    output_directory: Path,
    plot_paths: dict[str, Path],
    plot_modes: list[int] | None,
    plot_coefficients: list[int] | None,
    digits: int,
) -> None:
    from fluidmodes.pod_plots import (
        plot_energy_spectrum,
        plot_spatial_mode,
        plot_temporal_coefficient,
    )

    result_format = f"%.{digits}g"
    mode_numbers = np.arange(1, result.rank + 1)
    np.savetxt(
        output_directory / "singular_values.csv",
        np.column_stack((mode_numbers, result.singular_values)),
        delimiter=",",
        header="mode,singular_value",
        comments="",
        fmt=["%d", result_format],
    )
    np.savetxt(
        output_directory / "energy.csv",
        np.column_stack((mode_numbers, result.energy_fractions)),
        delimiter=",",
        header="mode,energy_fraction",
        comments="",
        fmt=["%d", result_format],
    )
    np.savetxt(
        output_directory / "coefficients.csv",
        np.column_stack((result.time, result.coefficients.T)),
        delimiter=",",
        header=",".join(("time", *(f"a{number}" for number in mode_numbers))),
        comments="",
        fmt=[COORDINATE_FORMAT] + result.rank * [result_format],
    )
    np.save(output_directory / "modes.npy", result.modes)
    if result.mean is not None:
        np.save(output_directory / "mean.npy", result.mean)

    plot_energy_spectrum(result, plot_paths["energy"])
    for mode_number in plot_modes or ():
        plot_spatial_mode(result, mode_number, plot_paths[f"mode_{mode_number}"])
    for mode_number in plot_coefficients or ():
        plot_temporal_coefficient(result, mode_number, plot_paths[f"coefficient_{mode_number}"])


def _write_dmd_output(
    result: DMDResult,
    output_directory: Path,
    plot_paths: dict[str, Path],
    plot_modes: list[int] | None,
    digits: int,
) -> None:
    from fluidmodes.dmd_plots import plot_eigenvalues, plot_spatial_mode

    mode_numbers = np.arange(1, result.rank + 1)
    eigenvalue_table = np.column_stack(
        (
            mode_numbers,
            result.eigenvalues.real,
            result.eigenvalues.imag,
            result.growth_rates,
            result.frequencies,
            np.abs(result.amplitudes),
            result.amplitudes.real,
            result.amplitudes.imag,
        )
    )
    np.savetxt(
        output_directory / "eigenvalues.csv",
        eigenvalue_table,
        delimiter=",",
        header=(
            "mode,eigenvalue_real,eigenvalue_imag,growth_rate_per_input_time,"
            "frequency_cycles_per_input_time,"
            "amplitude_magnitude,amplitude_real,amplitude_imag"
        ),
        comments="",
        fmt=["%d"] + 7 * [f"%.{digits}g"],
    )
    np.save(output_directory / "modes.npy", result.modes)
    np.save(output_directory / "eigenvalues.npy", result.eigenvalues)
    np.save(output_directory / "amplitudes.npy", result.amplitudes)
    np.save(output_directory / "dynamics.npy", result.dynamics)
    np.save(output_directory / "reconstruction.npy", result.reconstruction)
    if result.mean is not None:
        np.save(output_directory / "mean.npy", result.mean)

    plot_eigenvalues(result, plot_paths["eigenvalues"])
    for mode_number in plot_modes or ():
        plot_spatial_mode(result, mode_number, plot_paths[f"mode_{mode_number}"])


def _write_spod_output(
    result: SPODResult,
    output_directory: Path,
    plot_paths: dict[str, Path],
    plot_frequencies: list[float] | None,
    plot_modes: list[int] | None,
    digits: int,
) -> None:
    from fluidmodes.spod_plots import plot_eigenvalue_spectrum, plot_spatial_mode

    np.savetxt(
        output_directory / "eigenvalues.csv",
        np.column_stack((result.frequencies, result.eigenvalues)),
        delimiter=",",
        header=",".join(
            (
                "frequency_cycles_per_input_time",
                *(f"mode_{number}" for number in range(1, result.eigenvalues.shape[1] + 1)),
            )
        ),
        comments="",
        fmt=[COORDINATE_FORMAT] + result.eigenvalues.shape[1] * [f"%.{digits}g"],
    )
    np.save(output_directory / "eigenvalues.npy", result.eigenvalues)
    np.save(output_directory / "modes.npy", result.modes)
    if result.mean is not None:
        np.save(output_directory / "mean.npy", result.mean)

    plot_eigenvalue_spectrum(result, plot_paths["spectrum"])
    if plot_frequencies is not None:
        for frequency_index, frequency in enumerate(plot_frequencies, start=1):
            for mode_number in plot_modes or (1,):
                selected_frequency = plot_spatial_mode(
                    result,
                    frequency,
                    mode_number,
                    plot_paths[f"mode_{mode_number}_frequency_{frequency_index}"],
                )
                print(
                    f"Requested plot frequency {frequency:.6g}; selected nearest bin {selected_frequency:.6g}."
                )


if __name__ == "__main__":
    main()
