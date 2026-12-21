import pytest
import numpy as np
from PIL import Image

import fluidmodes.cli as cli_module
from fluidmodes import __version__
from fluidmodes.cli import main
from fluidmodes.pod import compute_pod
from fluidmodes.snapshots import SnapshotData
from fluidmodes.spod import SPODResult
from fluidmodes.tabular import read_csv, write_csv, write_txt
from manufactured import make_dmd_case, make_spod_case


def test_package_version_is_available() -> None:
    assert __version__ == "0.1.0"


@pytest.mark.parametrize(
    "arguments",
    [["--help"], ["pod", "--help"], ["dmd", "--help"], ["spod", "--help"]],
)
def test_help_commands_succeed(arguments: list[str], capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as error:
        main(arguments)

    assert error.value.code == 0
    assert "usage: fluidmodes" in capsys.readouterr().out


def test_no_command_is_a_usage_error(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as error:
        main([])

    assert error.value.code == 2
    captured = capsys.readouterr()
    assert "usage: fluidmodes" in captured.err
    assert "the following arguments are required: command" in captured.err
    assert captured.out == ""


def test_version_succeeds(capsys: pytest.CaptureFixture[str]) -> None:
    with pytest.raises(SystemExit) as error:
        main(["--version"])

    assert error.value.code == 0
    assert __version__ in capsys.readouterr().out


def test_spod_requires_its_input_and_spectral_settings() -> None:
    with pytest.raises(SystemExit) as error:
        main(["spod"])

    assert error.value.code == 2


def test_pod_csv_writes_results_with_mean_subtraction_by_default(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    input_path = tmp_path / "snapshots.csv"
    output_path = tmp_path / "pod_output"
    input_path.write_text("time,q1,q2\n0,1,4\n1,2,6\n2,3,8\n")

    assert main(["pod", str(input_path), "--rank", "1", "--output", str(output_path)]) == 0

    assert {path.name for path in output_path.iterdir()} == {
        "singular_values.csv",
        "energy.csv",
        "coefficients.csv",
        "modes.npy",
        "mean.npy",
        "figures",
    }
    assert {path.name for path in (output_path / "figures").iterdir()} == {"pod_energy.png"}
    assert np.load(output_path / "modes.npy").shape == (2, 1)
    assert np.allclose(np.load(output_path / "mean.npy"), [2.0, 6.0])

    expected = compute_pod(read_csv(input_path), rank=1)
    saved_singular_values = np.atleast_2d(
        np.loadtxt(output_path / "singular_values.csv", delimiter=",", skiprows=1)
    )
    saved_energy = np.atleast_2d(np.loadtxt(output_path / "energy.csv", delimiter=",", skiprows=1))
    saved_coefficients = np.loadtxt(output_path / "coefficients.csv", delimiter=",", skiprows=1)
    assert np.allclose(saved_singular_values[:, 1], expected.singular_values)
    assert np.allclose(saved_energy[:, 1], expected.energy_fractions)
    assert np.allclose(saved_coefficients[:, 0], expected.time)
    assert np.allclose(saved_coefficients[:, 1:], expected.coefficients.T)
    assert "Temporal mean subtracted: yes" in capsys.readouterr().out


def test_pod_txt_can_disable_mean_subtraction(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    input_path = tmp_path / "snapshots.txt"
    output_path = tmp_path / "pod_output"
    input_path.write_text("time q1 q2\n0 1 4\n1 2 6\n2 3 8\n")

    assert main(
        ["pod", str(input_path), "--rank", "1", "--no-subtract-mean", "--output", str(output_path)]
    ) == 0

    assert not (output_path / "mean.npy").exists()
    assert "Temporal mean subtracted: no" in capsys.readouterr().out


def test_pod_png_requires_dt_and_writes_requested_plots(tmp_path) -> None:
    paths = []
    for index, values in enumerate(([[0, 1], [2, 3]], [[1, 3], [2, 5]], [[3, 4], [5, 8]])):
        path = tmp_path / f"frame_{index}.png"
        Image.fromarray(np.array(values, dtype=np.uint8), mode="L").save(path)
        paths.append(path)
    output_path = tmp_path / "pod_output"

    with pytest.raises(SystemExit) as error:
        main(["pod", *(str(path) for path in paths), "--output", str(output_path)])
    assert error.value.code == 2
    assert not output_path.exists()

    assert main(
        [
            "pod",
            *(str(path) for path in paths),
            "--dt",
            "0.1",
            "--rank",
            "1",
            "--plot-modes",
            "1",
            "--plot-coefficients",
            "1",
            "--output",
            str(output_path),
        ]
    ) == 0
    assert (output_path / "figures" / "pod_mode_1.png").is_file()
    assert (output_path / "figures" / "pod_coefficient_1.png").is_file()


@pytest.mark.parametrize("command", [["pod"], ["dmd"], ["spod", "--block-size", "4"]])
def test_existing_output_directory_is_refused_before_the_input_is_read(
    tmp_path, capsys: pytest.CaptureFixture[str], command: list[str]
) -> None:
    output_path = tmp_path / "existing_output"
    output_path.mkdir()
    # The input does not exist, so only a check made before reading it can report the output directory.
    missing_input = tmp_path / "missing.csv"

    with pytest.raises(SystemExit) as error:
        main([command[0], str(missing_input), *command[1:], "--output", str(output_path)])

    assert error.value.code == 2
    assert "output directory already exists" in capsys.readouterr().err


def test_output_directory_created_during_the_analysis_is_refused(
    tmp_path, capsys: pytest.CaptureFixture[str], monkeypatch
) -> None:
    input_path = tmp_path / "snapshots.csv"
    output_path = tmp_path / "pod_output"
    write_csv(make_dmd_case().data, input_path)

    def compute_pod_while_another_program_creates_the_output(*args, **kwargs):
        output_path.mkdir()
        return compute_pod(*args, **kwargs)

    monkeypatch.setattr(cli_module, "compute_pod", compute_pod_while_another_program_creates_the_output)
    with pytest.raises(SystemExit) as error:
        main(["pod", str(input_path), "--output", str(output_path)])

    assert error.value.code == 2
    assert "output directory already exists" in capsys.readouterr().err


def test_runs_can_share_a_figures_directory(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    input_path = tmp_path / "snapshots.csv"
    figures_path = tmp_path / "results" / "figures"
    write_csv(make_dmd_case().data, input_path)

    for command in ("pod", "dmd"):
        output_path = tmp_path / "results" / command
        settings = ["--plot-modes", "1", "--output", str(output_path), "--figures", str(figures_path)]
        assert main([command, str(input_path), *settings]) == 0
        assert not (output_path / "figures").exists()
        assert f"Figures directory: {figures_path}\n" in capsys.readouterr().out

    assert {path.name for path in figures_path.iterdir()} == {
        "pod_energy.png",
        "pod_mode_1.png",
        "dmd_eigenvalues.png",
        "dmd_mode_1.png",
    }


@pytest.mark.parametrize(
    ("command", "plot"),
    [
        (["pod"], "pod_energy.png"),
        (["pod", "--plot-coefficients", "2"], "pod_coefficient_2.png"),
        (["dmd"], "dmd_eigenvalues.png"),
        (["dmd", "--plot-modes", "2"], "dmd_mode_2.png"),
        (["spod", "--block-size", "4"], "spod_spectrum.png"),
        (
            ["spod", "--block-size", "4", "--plot-frequency", "1", "--plot-frequency", "2", "--plot-modes", "2"],
            "spod_mode_2_frequency_2.png",
        ),
    ],
)
def test_a_plot_that_would_be_overwritten_is_refused_before_the_input_is_read(
    tmp_path, capsys: pytest.CaptureFixture[str], command: list[str], plot: str
) -> None:
    figures_path = tmp_path / "figures"
    figures_path.mkdir()
    (figures_path / plot).write_text("earlier plot")
    output_path = tmp_path / "output"
    # The input does not exist, so only a check made before reading it can report the plot.
    missing_input = tmp_path / "missing.csv"
    settings = ["--output", str(output_path), "--figures", str(figures_path)]

    with pytest.raises(SystemExit) as error:
        main([command[0], str(missing_input), *command[1:], *settings])

    assert error.value.code == 2
    assert f"plot already exists: {figures_path / plot}" in capsys.readouterr().err
    assert not output_path.exists()
    assert (figures_path / plot).read_text() == "earlier plot"


def test_a_figures_path_that_is_a_file_is_refused_before_the_input_is_read(
    tmp_path, capsys: pytest.CaptureFixture[str]
) -> None:
    figures_path = tmp_path / "figures"
    figures_path.write_text("")
    settings = ["--output", str(tmp_path / "output"), "--figures", str(figures_path)]

    with pytest.raises(SystemExit) as error:
        main(["pod", str(tmp_path / "missing.csv"), *settings])

    assert error.value.code == 2
    assert f"figures path exists and is not a directory: {figures_path}" in capsys.readouterr().err


def test_a_figures_directory_that_cannot_be_created_leaves_no_output_directory(
    tmp_path, capsys: pytest.CaptureFixture[str]
) -> None:
    input_path = tmp_path / "snapshots.csv"
    output_path = tmp_path / "output"
    write_csv(make_dmd_case().data, input_path)
    # A directory cannot be created inside a file.
    (tmp_path / "file").write_text("")
    figures_path = tmp_path / "file" / "figures"

    with pytest.raises(SystemExit) as error:
        main(["pod", str(input_path), "--output", str(output_path), "--figures", str(figures_path)])

    assert error.value.code == 2
    assert f"cannot create figures directory {figures_path}" in capsys.readouterr().err
    # The run can be repeated with the same output directory.
    assert not output_path.exists()


def test_pod_rejects_constant_data(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    input_path = tmp_path / "constant.csv"
    output_path = tmp_path / "pod_output"
    input_path.write_text("time,q1,q2\n0,0.1,2.7\n1,0.1,2.7\n2,0.1,2.7\n")

    with pytest.raises(SystemExit) as error:
        main(["pod", str(input_path), "--output", str(output_path)])

    assert error.value.code == 2
    assert "POD requires data that vary in time" in capsys.readouterr().err
    assert not output_path.exists()


def test_pod_rejects_mixed_input_types(tmp_path) -> None:
    csv_path = tmp_path / "snapshots.csv"
    png_path = tmp_path / "frame.png"
    csv_path.write_text("time,q1\n0,1\n1,2\n")
    Image.fromarray(np.zeros((2, 2), dtype=np.uint8), mode="L").save(png_path)

    with pytest.raises(SystemExit) as error:
        main(["pod", str(csv_path), str(png_path), "--dt", "0.1"])

    assert error.value.code == 2


def test_dmd_csv_writes_results_and_reports_raw_data_by_default(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    case = make_dmd_case()
    input_path = tmp_path / "snapshots.csv"
    output_path = tmp_path / "dmd_output"
    write_csv(case.data, input_path)

    assert main(["dmd", str(input_path), "--output", str(output_path)]) == 0

    assert {path.name for path in output_path.iterdir()} == {
        "eigenvalues.csv",
        "eigenvalues.npy",
        "modes.npy",
        "amplitudes.npy",
        "dynamics.npy",
        "reconstruction.npy",
        "figures",
    }
    assert {path.name for path in (output_path / "figures").iterdir()} == {"dmd_eigenvalues.png"}
    assert (output_path / "eigenvalues.csv").read_text().splitlines()[0] == (
        "mode,eigenvalue_real,eigenvalue_imag,growth_rate_per_input_time,"
        "frequency_cycles_per_input_time,amplitude_magnitude,amplitude_real,amplitude_imag"
    )
    table = np.atleast_2d(np.loadtxt(output_path / "eigenvalues.csv", delimiter=",", skiprows=1))
    saved_eigenvalues = table[:, 1] + 1j * table[:, 2]
    # The CSV file holds 8 significant digits; |lambda| is close to 1.
    for expected in case.eigenvalues:
        assert np.min(np.abs(saved_eigenvalues - expected)) < 1e-7
    assert np.allclose(np.load(output_path / "eigenvalues.npy"), saved_eigenvalues)
    assert np.load(output_path / "modes.npy").shape == (4, 4)
    assert np.load(output_path / "amplitudes.npy").shape == (4,)
    assert np.load(output_path / "dynamics.npy").shape == (4, 80)
    assert "Temporal mean subtracted: no" in capsys.readouterr().out


def test_dmd_csv_with_rounded_time_uses_and_reports_the_mean_spacing(
    tmp_path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Time step 1/3 written with four decimals: consecutive differences are 0.3333 or 0.3334.
    time = np.round(np.arange(80) / 3.0, 4)
    input_path = tmp_path / "snapshots.csv"
    output_path = tmp_path / "dmd_output"
    write_csv(SnapshotData(X=make_dmd_case().data.X, t=time), input_path)
    time_step = (time[-1] - time[0]) / 79

    assert main(["dmd", str(input_path), "--output", str(output_path)]) == 0

    assert f"Time step: {time_step:.6g}" in capsys.readouterr().out
    table = np.atleast_2d(np.loadtxt(output_path / "eigenvalues.csv", delimiter=",", skiprows=1))
    angles = np.arctan2(table[:, 2], table[:, 1])
    assert np.allclose(table[:, 4], angles / (2.0 * np.pi * time_step))


def test_dmd_txt_supports_rank_and_mean_subtraction(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    input_path = tmp_path / "snapshots.txt"
    output_path = tmp_path / "dmd_output"
    write_txt(make_dmd_case().data, input_path)

    assert main(
        ["dmd", str(input_path), "--rank", "2", "--subtract-mean", "--output", str(output_path)]
    ) == 0

    assert np.load(output_path / "modes.npy").shape == (4, 2)
    assert (output_path / "mean.npy").is_file()
    assert "Temporal mean subtracted: yes" in capsys.readouterr().out


def test_dmd_png_requires_dt_and_writes_requested_plot(tmp_path) -> None:
    paths = []
    for index, values in enumerate(([[0, 1], [2, 3]], [[1, 3], [2, 5]], [[3, 4], [5, 8]])):
        path = tmp_path / f"frame_{index}.png"
        Image.fromarray(np.array(values, dtype=np.uint8), mode="L").save(path)
        paths.append(path)
    output_path = tmp_path / "dmd_output"

    with pytest.raises(SystemExit) as error:
        main(["dmd", *(str(path) for path in paths), "--output", str(output_path)])
    assert error.value.code == 2

    assert main(
        [
            "dmd",
            *(str(path) for path in paths),
            "--dt",
            "0.1",
            "--rank",
            "1",
            "--plot-modes",
            "1",
            "--output",
            str(output_path),
        ]
    ) == 0
    assert (output_path / "figures" / "dmd_mode_1.png").is_file()


def test_dmd_rejects_nonuniform_time_and_existing_output_directory(tmp_path) -> None:
    input_path = tmp_path / "snapshots.csv"
    input_path.write_text("time,q1\n0,1\n0.1,2\n0.3,3\n")
    output_path = tmp_path / "dmd_output"

    with pytest.raises(SystemExit) as error:
        main(["dmd", str(input_path), "--output", str(output_path)])
    assert error.value.code == 2
    assert not output_path.exists()

    write_csv(make_dmd_case().data, input_path)
    output_path.mkdir()
    with pytest.raises(SystemExit) as error:
        main(["dmd", str(input_path), "--output", str(output_path)])
    assert error.value.code == 2


def test_dmd_cli_reports_zero_discrete_eigenvalue_cleanly(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    input_path = tmp_path / "zero_eigenvalue.csv"
    output_path = tmp_path / "dmd_output"
    input_path.write_text("time,q1,q2\n0,1,0\n1,0,1\n2,0,0.5\n")

    with pytest.raises(SystemExit) as error:
        main(["dmd", str(input_path), "--output", str(output_path)])

    captured = capsys.readouterr()
    assert error.value.code == 2
    assert "DMD produced a zero discrete eigenvalue" in captured.err
    assert "log(0)" not in captured.err
    assert not output_path.exists()


def test_spod_csv_and_txt_write_expected_results(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    case = make_spod_case()
    csv_path = tmp_path / "snapshots.csv"
    txt_path = tmp_path / "snapshots.txt"
    csv_output = tmp_path / "spod_csv_output"
    txt_output = tmp_path / "spod_txt_output"
    write_csv(case.data, csv_path)
    write_txt(case.data, txt_path)

    assert main(
        [
            "spod",
            str(csv_path),
            "--block-size",
            "100",
            "--plot-frequency",
            "5.1",
            "--output",
            str(csv_output),
        ]
    ) == 0
    assert main(
        [
            "spod",
            str(txt_path),
            "--block-size",
            "100",
            "--overlap",
            "0",
            "--modes",
            "1",
            "--no-subtract-mean",
            "--output",
            str(txt_output),
        ]
    ) == 0

    assert {path.name for path in csv_output.iterdir()} == {
        "eigenvalues.csv",
        "eigenvalues.npy",
        "modes.npy",
        "mean.npy",
        "figures",
    }
    assert {path.name for path in (csv_output / "figures").iterdir()} == {
        "spod_spectrum.png",
        "spod_mode_1_frequency_1.png",
    }
    eigenvalue_table = np.loadtxt(csv_output / "eigenvalues.csv", delimiter=",", skiprows=1)
    assert np.allclose(eigenvalue_table[:, 0], np.arange(51, dtype=float))
    assert np.allclose(np.load(csv_output / "eigenvalues.npy"), eigenvalue_table[:, 1:])
    assert np.load(csv_output / "modes.npy").shape == (51, 16, 1)
    assert not (txt_output / "mean.npy").exists()
    assert "Overlap fraction: 0.5" in capsys.readouterr().out


def test_spod_png_requires_dt_and_runs_on_manufactured_frames(tmp_path) -> None:
    case = make_spod_case()
    frame_paths = []
    for index, snapshot in enumerate(case.data.X.T):
        path = tmp_path / f"frame_{index}.png"
        values = np.rint(128.0 + 80.0 * snapshot).reshape(4, 4).astype(np.uint8)
        Image.fromarray(values, mode="L").save(path)
        frame_paths.append(path)
    output_path = tmp_path / "spod_png_output"

    with pytest.raises(SystemExit) as error:
        main(["spod", *(str(path) for path in frame_paths), "--block-size", "100"])
    assert error.value.code == 2

    assert main(
        [
            "spod",
            *(str(path) for path in frame_paths),
            "--dt",
            "0.01",
            "--block-size",
            "100",
            "--plot-frequency",
            "12",
            "--plot-modes",
            "1",
            "--output",
            str(output_path),
        ]
    ) == 0
    assert np.load(output_path / "modes.npy").shape == (51, 16, 1)
    assert (output_path / "figures" / "spod_mode_1_frequency_1.png").is_file()


def test_spod_reports_zero_energy_modes_and_refuses_to_plot_them(
    tmp_path, capsys: pytest.CaptureFixture[str], monkeypatch
) -> None:
    # The reporting and the plot refusal are FluidModes' own logic, so they are tested with a chosen
    # SPOD result: mode 3 has zero energy (NaN) at the first and last frequency, but not at the
    # second. The frequencies k / 0.96 show whether messages print 6 significant digits.
    modes = np.ones((3, 16, 3), dtype=complex)
    modes[[0, 2], :, 2] = np.nan
    chosen_result = SPODResult(
        frequencies=np.array([0.0, 1.0, 2.0]) / 0.96,
        eigenvalues=np.ones((3, 3)),
        modes=modes,
        block_size=100,
        overlap=0.5,
        n_blocks=3,
        time_step=0.01,
        mean=None,
        spatial_shape=None,
    )
    monkeypatch.setattr(cli_module, "compute_spod", lambda data, **settings: chosen_result)
    input_path = tmp_path / "snapshots.csv"
    write_csv(make_spod_case().data, input_path)

    def run_spod(output_name: str, *plot_options: str) -> int:
        settings = ["--block-size", "100", "--modes", "3", *plot_options]
        return main(["spod", str(input_path), *settings, "--output", str(tmp_path / output_name)])

    assert run_spod("spod_output", "--plot-frequency", "1", "--plot-modes", "3") == 0
    output = capsys.readouterr().out
    assert "Zero-energy mode 3 (saved as NaN): 2 of 3 frequencies" in output
    assert "Requested plot frequency 1; selected nearest bin 1.04167." in output
    assert (tmp_path / "spod_output" / "figures" / "spod_mode_3_frequency_1.png").is_file()

    with pytest.raises(SystemExit) as error:
        run_spod("refused_output", "--plot-frequency", "2.1", "--plot-modes", "3")
    assert error.value.code == 2
    assert "SPOD mode 3 has zero energy at frequency 2.08333 (nearest to 2.1)" in capsys.readouterr().err
    assert not (tmp_path / "refused_output").exists()


def test_spod_rejects_invalid_settings_and_existing_output(tmp_path) -> None:
    input_path = tmp_path / "snapshots.csv"
    output_path = tmp_path / "spod_output"
    write_csv(make_spod_case().data, input_path)

    for arguments in (
        ["--block-size", "3"],
        ["--block-size", "99"],
        ["--block-size", "100", "--overlap", "1"],
        ["--block-size", "4", "--overlap", "0.8"],
        ["--block-size", "150", "--overlap", "0"],
        ["--block-size", "100", "--modes", "4"],
    ):
        with pytest.raises(SystemExit) as error:
            main(["spod", str(input_path), *arguments, "--output", str(output_path)])
        assert error.value.code == 2
        assert not output_path.exists()

    output_path.mkdir()
    with pytest.raises(SystemExit) as error:
        main(["spod", str(input_path), "--block-size", "100", "--output", str(output_path)])
    assert error.value.code == 2


def significant_digits(field: str) -> int:
    """Count the significant digits of a number written in decimal or exponential form."""
    mantissa = field.lower().split("e")[0].lstrip("+-").replace(".", "")
    return len(mantissa.lstrip("0"))


def result_fields(path, first_column: int) -> list[str]:
    """Return the fields of a CSV result file from the given column on, without the header."""
    lines = path.read_text().splitlines()[1:]
    return [field for line in lines for field in line.split(",")[first_column:]]


@pytest.mark.parametrize("command", ["pod", "dmd", "spod"])
def test_csv_results_have_eight_significant_digits_by_default(tmp_path, command: str) -> None:
    case = make_spod_case() if command == "spod" else make_dmd_case()
    input_path = tmp_path / "snapshots.csv"
    output_path = tmp_path / "output"
    write_csv(case.data, input_path)
    settings = ["--block-size", "100"] if command == "spod" else []

    assert main([command, str(input_path), *settings, "--output", str(output_path)]) == 0

    result_files = {
        "pod": [("singular_values.csv", 1), ("energy.csv", 1), ("coefficients.csv", 1)],
        "dmd": [("eigenvalues.csv", 1)],
        "spod": [("eigenvalues.csv", 1)],
    }[command]
    for name, first_column in result_files:
        assert max(significant_digits(field) for field in result_fields(output_path / name, first_column)) == 8
    # The values agree with the exact results to within the rounding to 8 digits.
    table = np.atleast_2d(np.loadtxt(output_path / result_files[0][0], delimiter=",", skiprows=1))
    if command == "pod":
        exact = compute_pod(read_csv(input_path)).singular_values
        assert np.allclose(table[:, 1], exact, rtol=1e-7, atol=0.0)
    if command == "dmd":
        exact = np.load(output_path / "eigenvalues.npy")
        assert np.allclose(table[:, 1], exact.real, rtol=1e-7, atol=0.0)
        assert np.allclose(table[:, 2], exact.imag, rtol=1e-7, atol=0.0)
    if command == "spod":
        assert np.allclose(table[:, 1:], np.load(output_path / "eigenvalues.npy"), rtol=1e-7, atol=0.0)


def test_digits_17_writes_results_that_read_back_unchanged_and_1_is_accepted(tmp_path) -> None:
    input_path = tmp_path / "snapshots.csv"
    write_csv(make_dmd_case().data, input_path)

    assert main(["dmd", str(input_path), "--digits", "17", "--output", str(tmp_path / "digits_17")]) == 0
    assert main(["dmd", str(input_path), "--digits", "1", "--output", str(tmp_path / "digits_1")]) == 0

    table = np.loadtxt(tmp_path / "digits_17" / "eigenvalues.csv", delimiter=",", skiprows=1)
    exact = np.load(tmp_path / "digits_17" / "eigenvalues.npy")
    assert np.array_equal(table[:, 1] + 1j * table[:, 2], exact)
    assert max(significant_digits(field) for field in result_fields(tmp_path / "digits_1" / "eigenvalues.csv", 1)) == 1


def test_coordinate_columns_have_15_significant_digits_whatever_the_digits_setting(tmp_path) -> None:
    rng = np.random.default_rng(0)
    # Times with 10 decimal places (up to 12 significant digits) are read back unchanged ...
    exact_times = 0.1234567891 + np.arange(20)
    # ... and times computed as k * 0.1, such as 3 * 0.1 = 0.30000000000000004, show no round-off digits.
    computed_times = 0.1 * np.arange(20)
    for name, times in (("exact", exact_times), ("computed", computed_times)):
        input_path = tmp_path / f"{name}.csv"
        write_csv(SnapshotData(X=rng.standard_normal((3, 20)), t=times), input_path)
        assert main(["pod", str(input_path), "--digits", "3", "--output", str(tmp_path / name)]) == 0
    for name in ("singular_values.csv", "energy.csv", "coefficients.csv"):
        assert max(significant_digits(field) for field in result_fields(tmp_path / "exact" / name, 1)) == 3
    table = np.loadtxt(tmp_path / "exact" / "coefficients.csv", delimiter=",", skiprows=1)
    assert np.array_equal(table[:, 0], read_csv(tmp_path / "exact.csv").t)
    assert (tmp_path / "computed" / "coefficients.csv").read_text().splitlines()[4].startswith("0.3,")

    # SPOD's frequency column stays distinct even with 1 significant digit for the eigenvalues.
    spod_input = tmp_path / "spod.csv"
    write_csv(make_spod_case().data, spod_input)
    assert main(["spod", str(spod_input), "--block-size", "100", "--digits", "1", "--output", str(tmp_path / "spod")]) == 0
    table = np.loadtxt(tmp_path / "spod" / "eigenvalues.csv", delimiter=",", skiprows=1)
    assert np.array_equal(table[:, 0], np.arange(51.0))
    assert max(significant_digits(field) for field in result_fields(tmp_path / "spod" / "eigenvalues.csv", 1)) == 1


@pytest.mark.parametrize("digits", ["0", "18"])
def test_digits_outside_1_to_17_are_rejected_before_the_input_is_read(
    tmp_path, capsys: pytest.CaptureFixture[str], digits: str
) -> None:
    # The input does not exist, so only a check made before reading it can report the setting.
    with pytest.raises(SystemExit) as error:
        main(["pod", str(tmp_path / "missing.csv"), "--digits", digits, "--output", str(tmp_path / "out")])

    assert error.value.code == 2
    assert f"--digits must be between 1 and 17, but {digits} was given" in capsys.readouterr().err


def test_dmd_prints_the_time_step_with_six_significant_digits(
    tmp_path, capsys: pytest.CaptureFixture[str]
) -> None:
    input_path = tmp_path / "snapshots.csv"
    write_csv(SnapshotData(X=make_dmd_case().data.X, t=np.arange(80) * 0.0123456789), input_path)

    assert main(["dmd", str(input_path), "--output", str(tmp_path / "dmd_output")]) == 0

    assert "Time step: 0.0123457\n" in capsys.readouterr().out


def test_spod_prints_its_summary_numbers_with_six_significant_digits(
    tmp_path, capsys: pytest.CaptureFixture[str]
) -> None:
    # Blocks of 96 snapshots at a time step of 0.01 give a frequency resolution of 1.0416666...
    input_path = tmp_path / "snapshots.csv"
    write_csv(make_spod_case().data, input_path)
    settings = ["--block-size", "96", "--plot-frequency", "5.1"]

    assert main(["spod", str(input_path), *settings, "--output", str(tmp_path / "spod_output")]) == 0

    output = capsys.readouterr().out
    assert "Frequency resolution: 1.04167\n" in output
    assert "Requested plot frequency 5.1; selected nearest bin 5.20833." in output


def grid_fields(*, n_time: int, noise: float) -> tuple[np.ndarray, np.ndarray]:
    """Return the times and the 4 x 6 fields, time first, with a wave travelling along row 0 only.

    The wave has a frequency of 0.5 at a time step of 0.1; ``noise`` adds a fixed-seed random
    field everywhere, so that the snapshot matrix has full rank.
    """
    t = np.arange(n_time) * 0.1
    fields = noise * np.random.default_rng(0).standard_normal((n_time, 4, 6))
    fields[:, 0, :] += np.sin(2.0 * np.pi * (np.arange(6) / 6.0 - 0.5 * t[:, None]))
    return t, fields


def write_grid_table(path, *, n_time: int, noise: float) -> None:
    """Write the fields of :func:`grid_fields` as a table, row by row."""
    t, fields = grid_fields(n_time=n_time, noise=noise)
    write_csv(SnapshotData(X=fields.reshape(n_time, -1).T, t=t), path)


def drawn_images(figures) -> list:
    return [image for figure in figures for axis in figure.axes for image in axis.get_images()]


def test_grid_shape_plots_pod_modes_of_a_table_as_upright_images(tmp_path, figures) -> None:
    input_path = tmp_path / "grid.csv"
    output_path = tmp_path / "pod_output"
    write_grid_table(input_path, n_time=40, noise=0.0)
    settings = ["--grid-shape", "4", "6", "--rank", "2", "--plot-modes", "1"]

    assert main(["pod", str(input_path), *settings, "--output", str(output_path)]) == 0

    (image,) = drawn_images(figures)
    mode = np.load(output_path / "modes.npy")[:, 0]
    assert image.origin == "upper"
    assert np.array_equal(image.get_array(), mode.reshape(4, 6))
    # Only row 0 of the fields varies, so the mode is drawn in the top row of the image.
    drawn = np.abs(image.get_array())
    assert drawn[0].max() > 0.1
    assert drawn[1:].max() <= 1e-12 * drawn[0].max()


@pytest.mark.parametrize(
    "command",
    [["dmd", "--rank", "2", "--plot-modes", "1"], ["spod", "--block-size", "20", "--plot-frequency", "0.5"]],
)
def test_grid_shape_plots_dmd_and_spod_modes_of_a_table_as_images(tmp_path, figures, command: list[str]) -> None:
    input_path = tmp_path / "grid.csv"
    write_grid_table(input_path, n_time=80, noise=0.01)

    assert main([command[0], str(input_path), *command[1:], "--grid-shape", "4", "6", "--output", str(tmp_path / "out")]) == 0

    images = drawn_images(figures)
    assert len(images) == 2  # real and imaginary part
    assert all(image.origin == "upper" and image.get_array().shape == (4, 6) for image in images)


def test_grid_shape_leaves_spod_results_unchanged(tmp_path) -> None:
    # SPOD is the only analysis that passes the grid to its backend.
    input_path = tmp_path / "grid.csv"
    write_grid_table(input_path, n_time=80, noise=0.01)
    for name, extra in (("flat", []), ("grid", ["--grid-shape", "4", "6"])):
        assert main(["spod", str(input_path), "--block-size", "20", "--modes", "2", *extra, "--output", str(tmp_path / name)]) == 0

    flat, grid = (np.load(tmp_path / name / "eigenvalues.npy") for name in ("flat", "grid"))
    assert np.allclose(grid, flat, rtol=1e-12, atol=1e-14 * np.max(flat))
    # The complex phase of each mode is arbitrary, so the modes are compared up to a phase factor.
    flat, grid = (np.load(tmp_path / name / "modes.npy") for name in ("flat", "grid"))
    correlation = np.abs(np.sum(flat.conj() * grid, axis=1)) / (
        np.linalg.norm(flat, axis=1) * np.linalg.norm(grid, axis=1)
    )
    assert np.allclose(correlation, 1.0, rtol=0.0, atol=1e-10)


def test_grid_shape_must_match_the_number_of_table_columns(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    input_path = tmp_path / "grid.csv"
    output_path = tmp_path / "pod_output"
    write_grid_table(input_path, n_time=40, noise=0.0)

    with pytest.raises(SystemExit) as error:
        main(["pod", str(input_path), "--grid-shape", "4", "5", "--output", str(output_path)])

    assert error.value.code == 2
    assert "--grid-shape 4 5 gives 20 grid points, but the table has 24 data columns." in capsys.readouterr().err
    assert not output_path.exists()


@pytest.mark.parametrize("grid_shape", [["0", "24"], ["-4", "-6"]])
def test_grid_shape_needs_positive_integers_before_the_input_is_read(
    tmp_path, capsys: pytest.CaptureFixture[str], grid_shape: list[str]
) -> None:
    # The input does not exist, so only a check made before reading it can report the setting.
    with pytest.raises(SystemExit) as error:
        main(["pod", str(tmp_path / "missing.csv"), "--grid-shape", *grid_shape, "--output", str(tmp_path / "out")])

    assert error.value.code == 2
    expected = f"--grid-shape needs two positive integers, but {grid_shape[0]} {grid_shape[1]} was given."
    assert expected in capsys.readouterr().err


def test_grid_shape_is_rejected_for_png_input(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    paths = []
    for index in range(3):
        path = tmp_path / f"frame_{index}.png"
        Image.fromarray(np.full((2, 3), 10 * index, dtype=np.uint8), mode="L").save(path)
        paths.append(str(path))

    with pytest.raises(SystemExit) as error:
        main(["pod", *paths, "--dt", "0.1", "--grid-shape", "2", "3", "--output", str(tmp_path / "out")])

    assert error.value.code == 2
    assert "--grid-shape is only valid for CSV/TXT/NPZ input; PNG frames carry their own size." in capsys.readouterr().err


def assert_close(first: np.ndarray, second: np.ndarray) -> None:
    assert np.allclose(first, second, rtol=1e-12, atol=1e-14 * np.max(np.abs(first)))


def assert_equal_up_to_phase(first: np.ndarray, second: np.ndarray, axis: int) -> None:
    """Assert that the vectors along ``axis`` agree up to one factor of modulus 1 each.

    The sign of a POD mode and the complex phase of a DMD or SPOD mode are arbitrary.
    """
    first_norms, second_norms = np.linalg.norm(first, axis=axis), np.linalg.norm(second, axis=axis)
    assert_close(first_norms, second_norms)
    correlation = np.abs(np.sum(first.conj() * second, axis=axis)) / (first_norms * second_norms)
    assert np.allclose(correlation, 1.0, rtol=0.0, atol=1e-10)


@pytest.mark.parametrize("command", [["pod"], ["dmd", "--rank", "2"], ["spod", "--block-size", "20", "--modes", "2"]])
@pytest.mark.parametrize("fields", [False, True])
def test_npz_input_gives_the_results_of_the_equivalent_table(tmp_path, command: list[str], fields: bool) -> None:
    # NPZ snapshots of shape (n_t, 4, 6) carry their grid, like a table read with --grid-shape 4 6;
    # snapshots of shape (n_t, 24) have none, like a table read without it.
    t, values = grid_fields(n_time=80, noise=0.01)
    write_grid_table(tmp_path / "grid.csv", n_time=80, noise=0.01)
    np.savez(tmp_path / "grid.npz", time=t, snapshots=values if fields else values.reshape(80, -1))
    grid_shape = ["--grid-shape", "4", "6"] if fields else []

    # 17 digits make the CSV results exact copies of the computed values, so that the tolerances
    # below compare the computations rather than the rounding to the default 8 digits.
    settings = [*command[1:], "--digits", "17"]
    assert main([command[0], str(tmp_path / "grid.csv"), *settings, *grid_shape, "--output", str(tmp_path / "csv")]) == 0
    assert main([command[0], str(tmp_path / "grid.npz"), *settings, "--output", str(tmp_path / "npz")]) == 0

    def load(name: str) -> tuple[np.ndarray, np.ndarray]:
        if name.endswith(".npy"):
            return tuple(np.load(tmp_path / run / name) for run in ("csv", "npz"))
        return tuple(np.loadtxt(tmp_path / run / name, delimiter=",", skiprows=1, ndmin=2) for run in ("csv", "npz"))

    assert {path.name for path in (tmp_path / "csv").iterdir()} == {path.name for path in (tmp_path / "npz").iterdir()}
    if command[0] == "pod":
        for name in ("singular_values.csv", "energy.csv", "mean.npy"):
            assert_close(*load(name))
        assert_equal_up_to_phase(*load("modes.npy"), axis=0)
        from_table, from_npz = load("coefficients.csv")
        assert_close(from_table[:, 0], from_npz[:, 0])  # the time column
        assert_equal_up_to_phase(from_table[:, 1:], from_npz[:, 1:], axis=0)
    elif command[0] == "dmd":
        for name in ("eigenvalues.npy", "reconstruction.npy"):
            assert_close(*load(name))
        assert_equal_up_to_phase(*load("modes.npy"), axis=0)
        assert_close(*(np.abs(amplitudes) for amplitudes in load("amplitudes.npy")))
    else:
        for name in ("eigenvalues.npy", "mean.npy"):
            assert_close(*load(name))
        assert_equal_up_to_phase(*load("modes.npy"), axis=1)


def test_npz_fields_plot_modes_as_upright_images_without_grid_shape(tmp_path, figures) -> None:
    t, values = grid_fields(n_time=40, noise=0.0)
    np.savez(tmp_path / "grid.npz", time=t, snapshots=values)

    settings = ["--rank", "2", "--plot-modes", "1", "--output", str(tmp_path / "out")]
    assert main(["pod", str(tmp_path / "grid.npz"), *settings]) == 0

    (image,) = drawn_images(figures)
    mode = np.load(tmp_path / "out" / "modes.npy")[:, 0]
    assert image.origin == "upper"
    assert np.array_equal(image.get_array(), mode.reshape(4, 6))
    # Only row 0 of the fields varies, so the mode is drawn in the top row of the image.
    drawn = np.abs(image.get_array())
    assert drawn[1:].max() <= 1e-12 * drawn[0].max()


def test_grid_shape_may_repeat_but_not_change_the_grid_of_npz_fields(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    t, values = grid_fields(n_time=40, noise=0.0)
    path = tmp_path / "grid.npz"
    np.savez(path, time=t, snapshots=values)

    assert main(["pod", str(path), "--grid-shape", "4", "6", "--rank", "2", "--output", str(tmp_path / "same")]) == 0
    with pytest.raises(SystemExit) as error:
        main(["pod", str(path), "--grid-shape", "6", "4", "--output", str(tmp_path / "changed")])

    assert error.value.code == 2
    expected = (
        "--grid-shape 6 4 does not match the 4 x 6 fields of the NPZ file, which carries its own grid; "
        "omit --grid-shape."
    )
    assert expected in capsys.readouterr().err
    assert not (tmp_path / "changed").exists()


def test_grid_shape_applies_to_npz_snapshots_without_a_grid(
    tmp_path, figures, capsys: pytest.CaptureFixture[str]
) -> None:
    t, values = grid_fields(n_time=40, noise=0.0)
    path = tmp_path / "flat.npz"
    np.savez(path, time=t, snapshots=values.reshape(40, -1))

    with pytest.raises(SystemExit) as error:
        main(["pod", str(path), "--grid-shape", "4", "5", "--output", str(tmp_path / "wrong")])
    assert error.value.code == 2
    assert "--grid-shape 4 5 gives 20 grid points, but each NPZ snapshot has 24 values." in capsys.readouterr().err

    settings = ["--rank", "2", "--plot-modes", "1", "--output", str(tmp_path / "out")]
    assert main(["pod", str(path), "--grid-shape", "4", "6", *settings]) == 0
    (image,) = drawn_images(figures)
    assert np.array_equal(image.get_array(), np.load(tmp_path / "out" / "modes.npy")[:, 0].reshape(4, 6))


def test_grid_shape_draws_npz_fields_with_more_axes_as_one_image(tmp_path, figures) -> None:
    # Two components on the 4 x 6 grid, shape (n_t, 2, 4, 6): drawn as lines without --grid-shape,
    # and as one 8 x 6 image, the first component above the second, with --grid-shape 8 6.
    t, values = grid_fields(n_time=40, noise=0.0)
    path = tmp_path / "components.npz"
    np.savez(path, time=t, snapshots=np.stack([values, -0.5 * values], axis=1))

    settings = ["--rank", "2", "--plot-modes", "1"]
    assert main(["pod", str(path), *settings, "--output", str(tmp_path / "lines")]) == 0
    assert drawn_images(figures) == []
    assert main(["pod", str(path), *settings, "--grid-shape", "8", "6", "--output", str(tmp_path / "image")]) == 0

    (image,) = drawn_images(figures)
    drawn = image.get_array()
    assert np.array_equal(drawn, np.load(tmp_path / "image" / "modes.npy")[:, 0].reshape(8, 6))
    assert np.allclose(drawn[4:], -0.5 * drawn[:4], rtol=0.0, atol=1e-12 * np.abs(drawn).max())


@pytest.mark.parametrize(
    ("other_inputs", "options", "message"),
    [
        ([], ["--dt", "0.1"], "--dt is only valid for PNG input."),
        (["grid.csv"], [], "POD input must be one CSV/TXT/NPZ file or only PNG frames."),
        (["frame.png"], ["--dt", "0.1"], "POD input must be one CSV/TXT/NPZ file or only PNG frames."),
        (["second.npz"], [], "POD NPZ input requires exactly one file."),
    ],
)
def test_npz_input_rejects_dt_and_other_inputs(
    tmp_path, capsys: pytest.CaptureFixture[str], other_inputs: list[str], options: list[str], message: str
) -> None:
    t, values = grid_fields(n_time=40, noise=0.0)
    for name in ("grid.npz", "second.npz"):
        np.savez(tmp_path / name, time=t, snapshots=values)
    write_grid_table(tmp_path / "grid.csv", n_time=40, noise=0.0)
    Image.fromarray(np.zeros((2, 2), dtype=np.uint8), mode="L").save(tmp_path / "frame.png")
    inputs = [str(tmp_path / name) for name in ("grid.npz", *other_inputs)]

    with pytest.raises(SystemExit) as error:
        main(["pod", *inputs, *options, "--output", str(tmp_path / "out")])

    assert error.value.code == 2
    assert message in capsys.readouterr().err
    assert not (tmp_path / "out").exists()


def test_npz_reader_errors_are_reported_as_usage_errors(tmp_path, capsys: pytest.CaptureFixture[str]) -> None:
    path = tmp_path / "typo.npz"
    np.savez(path, t=np.arange(3.0), snapshots=np.ones((3, 2)))

    with pytest.raises(SystemExit) as error:
        main(["pod", str(path), "--output", str(tmp_path / "out")])

    assert error.value.code == 2
    expected = f"{path}: unexpected array 't'; an NPZ file must hold exactly the arrays 'time' and 'snapshots'."
    assert expected in capsys.readouterr().err
    assert not (tmp_path / "out").exists()
