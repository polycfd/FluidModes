import pickle
import struct
import zipfile

import numpy as np
import pytest

from manufactured import make_pod_case
from fluidmodes.npz import read_npz, write_npz
from fluidmodes.snapshots import SnapshotData
from fluidmodes.tabular import read_csv, write_csv


def test_read_npz_converts_time_first_rows_to_snapshot_columns(tmp_path) -> None:
    path = tmp_path / "snapshots.npz"
    np.savez(path, time=[0.0, 0.5], snapshots=[[1.0, 10.0], [2.0, 20.0]])

    data = read_npz(path)

    assert np.array_equal(data.t, [0.0, 0.5])
    assert np.array_equal(data.X, [[1.0, 2.0], [10.0, 20.0]])
    assert data.spatial_shape is None
    assert data.labels is None


@pytest.mark.parametrize("compressed", [False, True])
def test_manufactured_data_round_trips_through_npz_files(tmp_path, compressed: bool) -> None:
    original = make_pod_case().data
    path = tmp_path / "pod.npz"

    write_npz(original, path, compressed=compressed)
    restored = read_npz(path)

    # Double precision is stored as it is, so the round trip is exact. NPZ files hold no labels.
    assert np.array_equal(restored.X, original.X)
    assert np.array_equal(restored.t, original.t)
    assert restored.spatial_shape == original.spatial_shape == (2, 2)
    assert restored.labels is None


@pytest.mark.parametrize("save", [np.savez, np.savez_compressed])
def test_single_precision_snapshots_are_read_as_double_precision(tmp_path, save) -> None:
    original = make_pod_case().data
    path = tmp_path / "pod.npz"
    save(path, time=original.t, snapshots=original.X.T.astype(np.float32))

    restored = read_npz(path)

    # Rounding to single precision is the only change: converting back to double is exact.
    assert restored.X.dtype == np.float64
    assert np.array_equal(restored.X, original.X.astype(np.float32).astype(np.float64))
    assert np.array_equal(restored.t, original.t)


def test_integer_arrays_are_converted_to_double_precision(tmp_path) -> None:
    path = tmp_path / "frames.npz"
    np.savez(path, time=np.arange(3), snapshots=np.array([[0, 1], [2, 3], [5, 255]], dtype=np.uint8))

    data = read_npz(path)

    assert data.X.dtype == np.float64 and data.t.dtype == np.float64
    assert np.array_equal(data.X, [[0.0, 2.0, 5.0], [1.0, 3.0, 255.0]])
    assert np.array_equal(data.t, [0.0, 1.0, 2.0])


def test_fields_keep_their_grid_and_give_the_matrix_of_the_flattened_table(tmp_path) -> None:
    t = np.arange(5) * 0.1
    fields = np.random.default_rng(0).standard_normal((5, 3, 4))
    np.savez(tmp_path / "fields.npz", time=t, snapshots=fields)
    write_csv(SnapshotData(X=fields.reshape(5, -1).T, t=t), tmp_path / "fields.csv")

    from_npz = read_npz(tmp_path / "fields.npz")
    from_table = read_csv(tmp_path / "fields.csv")

    assert from_npz.spatial_shape == (3, 4)
    assert from_table.spatial_shape is None
    # The table holds 17 significant digits, which reproduce every double exactly.
    assert np.array_equal(from_npz.X, from_table.X)
    assert np.array_equal(from_npz.t, from_table.t)


def test_fields_with_more_axes_keep_their_shape(tmp_path) -> None:
    path = tmp_path / "velocity.npz"
    fields = np.random.default_rng(0).standard_normal((5, 2, 3, 4))  # u and v on a 3 x 4 grid
    np.savez(path, time=np.arange(5.0), snapshots=fields)

    data = read_npz(path)

    assert data.spatial_shape == (2, 3, 4)
    assert np.array_equal(data.X, fields.reshape(5, -1).T)


def test_double_precision_snapshots_are_not_copied(tmp_path, monkeypatch) -> None:
    path = tmp_path / "fields.npz"
    np.savez(path, time=np.arange(5.0), snapshots=np.random.default_rng(0).standard_normal((5, 3, 4)))
    loaded = {}
    read_array = np.lib.npyio.NpzFile.__getitem__

    def record_array(archive, name):
        loaded[name] = read_array(archive, name)
        return loaded[name]

    monkeypatch.setattr(np.lib.npyio.NpzFile, "__getitem__", record_array)
    data = read_npz(path)

    # X is a transposed view of the array read from the file, as for tables.
    assert np.shares_memory(data.X, loaded["snapshots"])


@pytest.mark.parametrize(
    ("arrays", "message"),
    [
        (
            {"snapshots": np.ones((3, 2))},
            "missing array 'time'; an NPZ file must hold exactly the arrays 'time' and 'snapshots'.",
        ),
        (
            {"time": np.arange(3.0)},
            "missing array 'snapshots'; an NPZ file must hold exactly the arrays 'time' and 'snapshots'.",
        ),
        (
            {"t": np.arange(3.0), "snapshots": np.ones((3, 2))},
            "unexpected array 't'; an NPZ file must hold exactly the arrays 'time' and 'snapshots'.",
        ),
        (
            {"time": np.arange(3.0), "snapshots": np.ones((3, 2)), "x": np.arange(2.0), "y": np.arange(1.0)},
            "unexpected arrays 'x', 'y'; an NPZ file must hold exactly the arrays 'time' and 'snapshots'.",
        ),
        (
            {"time": np.arange(6.0).reshape(3, 2), "snapshots": np.ones((3, 2))},
            "'time' must be one-dimensional, but has the shape (3, 2).",
        ),
        (
            {"time": np.arange(4.0), "snapshots": np.ones((3, 2))},
            "'time' has 4 values, but 'snapshots' has 3 along its first axis, the time axis.",
        ),
        (
            {"time": np.arange(3.0), "snapshots": np.arange(3.0)},
            "'snapshots' must have time on its first axis and at least one further axis, but has the "
            "shape (3,); for a single signal, use the shape (n_t, 1).",
        ),
        (
            {"time": np.arange(3.0), "snapshots": np.ones((3, 2), dtype=complex)},
            "'snapshots' must hold real numbers (integers or floating-point numbers), but has the data "
            "type complex128.",
        ),
        (
            {"time": np.arange(3.0), "snapshots": np.ones((3, 2), dtype=bool)},
            "'snapshots' must hold real numbers (integers or floating-point numbers), but has the data "
            "type bool.",
        ),
        (
            {"time": np.arange(3).astype("datetime64[s]"), "snapshots": np.ones((3, 2))},
            "'time' must hold real numbers (integers or floating-point numbers), but has the data type "
            "datetime64[s].",
        ),
        (
            {"time": np.arange(3.0), "snapshots": np.array([[1.0, 2.0], [np.nan, 3.0], [4.0, 5.0]])},
            "Snapshot matrix X must contain only finite values.",
        ),
        (
            {"time": np.array([0.0, np.inf, 2.0]), "snapshots": np.ones((3, 2))},
            "Time coordinates t must contain only finite values.",
        ),
        (
            {"time": np.array([0.0, 0.2, 0.1]), "snapshots": np.ones((3, 2))},
            "Time coordinates t must be strictly increasing.",
        ),
        (
            {"time": np.array([2, 1, 0], dtype=np.uint32), "snapshots": np.ones((3, 2))},
            "Time coordinates t must be strictly increasing.",
        ),
    ],
)
def test_read_npz_rejects_malformed_input(tmp_path, arrays: dict, message: str) -> None:
    path = tmp_path / "invalid.npz"
    np.savez(path, **arrays)

    with pytest.raises(ValueError) as error:
        read_npz(path)

    assert str(error.value) == f"{path}: {message}"


def test_object_arrays_are_rejected_without_unpickling(tmp_path, monkeypatch) -> None:
    path = tmp_path / "objects.npz"
    np.savez(path, time=np.arange(2.0), snapshots=np.array([[1.0, None], [2.0, "text"]], dtype=object))

    def refuse_to_unpickle(*args, **kwargs):
        raise AssertionError("the reader unpickled data")

    monkeypatch.setattr(pickle, "load", refuse_to_unpickle)
    monkeypatch.setattr(pickle, "loads", refuse_to_unpickle)
    with pytest.raises(ValueError) as error:
        read_npz(path)

    assert str(error.value).startswith(f"{path}: cannot read the array 'snapshots': ")


@pytest.mark.parametrize("compressed", [False, True])
def test_damaged_archives_are_rejected(tmp_path, compressed: bool) -> None:
    path = tmp_path / "damaged.npz"
    save = np.savez_compressed if compressed else np.savez
    save(path, time=np.arange(3.0), snapshots=np.ones((3, 2)))
    with zipfile.ZipFile(path) as archive:
        member = archive.getinfo("snapshots.npy")
    content = bytearray(path.read_bytes())
    # The stored data of a member follow its 30-byte local header, its name, and its extra field.
    name_length, extra_length = struct.unpack("<HH", content[member.header_offset + 26 : member.header_offset + 30])
    start = member.header_offset + 30 + name_length + extra_length
    if compressed:
        # The lowest three bits of a deflate stream are the header of its first block: 0b111 is a
        # final block of the reserved type 3, which every decompressor rejects.
        content[start] = 0b111
    else:
        # Changing the last value leaves the data readable but no longer matching their CRC-32.
        content[start + member.compress_size - 1] ^= 0xFF
    path.write_bytes(content)

    with pytest.raises(ValueError) as error:
        read_npz(path)

    assert str(error.value).startswith(f"{path}: cannot read the array 'snapshots': ")


@pytest.mark.parametrize("content", ["text", "empty"])
def test_files_that_are_not_archives_are_rejected(tmp_path, content: str) -> None:
    path = tmp_path / "data.npz"
    path.write_text("time,q1\n0,1\n1,2\n" if content == "text" else "")

    with pytest.raises(ValueError) as error:
        read_npz(path)

    assert str(error.value) == f"{path}: expected an NPZ archive written with numpy.savez or numpy.savez_compressed."


def test_a_single_array_written_by_numpy_save_is_rejected(tmp_path) -> None:
    path = tmp_path / "data.npz"
    with path.open("wb") as file:
        np.save(file, np.ones((3, 2)))

    with pytest.raises(ValueError) as error:
        read_npz(path)

    assert str(error.value) == (
        f"{path}: expected an NPZ archive with the arrays 'time' and 'snapshots', but the file holds "
        "a single array, as written by numpy.save."
    )
