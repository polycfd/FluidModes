"""Translate between NumPy NPZ archives and FluidModes snapshot matrices."""

from __future__ import annotations

import zipfile
import zlib
from math import prod
from pathlib import Path

import numpy as np

from fluidmodes.snapshots import SnapshotData

ARRAY_NAMES = ("time", "snapshots")
_EXPECTED_ARRAYS = "an NPZ file must hold exactly the arrays 'time' and 'snapshots'"


def read_npz(path: str | Path) -> SnapshotData:
    """Read the arrays ``time`` and ``snapshots`` of an NPZ archive into ``X[n_dof, n_time]``.

    ``snapshots`` has time on its first axis, shape ``(n_time,) + field_shape``. Each snapshot
    is flattened in C order, and ``X`` is a transposed view of the flattened array, as for
    tables. A 2-D or larger ``field_shape`` is kept as ``spatial_shape``; ``(n_time, n_dof)``
    arrays, like tables, have none. The archive is loaded without pickle support, so object
    arrays are rejected and no pickled code is run.

    Double-precision snapshots in C order are used without a copy. Other arrays are copied once,
    so reading needs at most twice the memory of the final matrix, apart from one temporary byte
    per value for the check of finite values: 1.5 times for single precision (4 bytes per stored
    and 8 per converted value), and twice for snapshots with two or more field axes stored in
    Fortran order, which are copied when flattened, or for double-precision values in
    non-native byte order.
    """
    source = Path(path)
    try:
        loaded = np.load(source, allow_pickle=False)
    except (ValueError, EOFError, zipfile.BadZipFile) as error:
        raise ValueError(
            f"{source}: expected an NPZ archive written with numpy.savez or numpy.savez_compressed."
        ) from error
    if not isinstance(loaded, np.lib.npyio.NpzFile):
        raise ValueError(
            f"{source}: expected an NPZ archive with the arrays 'time' and 'snapshots', but the "
            "file holds a single array, as written by numpy.save."
        )

    with loaded as archive:
        unexpected = sorted(set(archive.files) - set(ARRAY_NAMES))
        if unexpected:
            raise ValueError(f"{source}: unexpected {_array_list(unexpected)}; {_EXPECTED_ARRAYS}.")
        missing = [name for name in ARRAY_NAMES if name not in archive.files]
        if missing:
            raise ValueError(f"{source}: missing {_array_list(missing)}; {_EXPECTED_ARRAYS}.")
        arrays = {}
        for name in ARRAY_NAMES:
            try:
                arrays[name] = archive[name]
            # A damaged archive fails its CRC check or, if compressed, its decompression.
            except (ValueError, zipfile.BadZipFile, zlib.error) as error:
                raise ValueError(f"{source}: cannot read the array '{name}': {error}.") from error

    time, snapshots = arrays["time"], arrays["snapshots"]
    for name, array in arrays.items():
        # Real integers and floating-point numbers convert to double precision without loss of
        # meaning; complex numbers, booleans, text, and dates do not.
        if array.dtype.kind not in "iuf":
            raise ValueError(
                f"{source}: '{name}' must hold real numbers (integers or floating-point numbers), "
                f"but has the data type {array.dtype}."
            )
    if time.ndim != 1:
        raise ValueError(f"{source}: 'time' must be one-dimensional, but has the shape {time.shape}.")
    if snapshots.ndim < 2:
        raise ValueError(
            f"{source}: 'snapshots' must have time on its first axis and at least one further axis, "
            f"but has the shape {snapshots.shape}; for a single signal, use the shape (n_t, 1)."
        )
    if snapshots.shape[0] != time.size:
        raise ValueError(
            f"{source}: 'time' has {time.size} values, but 'snapshots' has {snapshots.shape[0]} "
            "along its first axis, the time axis."
        )

    field_shape = snapshots.shape[1:]
    try:
        # Snapshots become columns, as for tables; SnapshotData converts to double precision.
        return SnapshotData(
            X=snapshots.reshape(time.size, prod(field_shape)).T,
            t=time,
            spatial_shape=field_shape if len(field_shape) > 1 else None,
        )
    except ValueError as error:
        raise ValueError(f"{source}: {error}") from error


def write_npz(data: SnapshotData, path: str | Path, *, compressed: bool = False) -> None:
    """Write snapshots as the ``time`` and ``snapshots`` arrays accepted by :func:`read_npz`.

    ``snapshots`` has time on its first axis, followed by ``data.spatial_shape`` or, without
    one, the degrees of freedom. Labels are not stored. ``compressed`` selects
    ``numpy.savez_compressed`` instead of ``numpy.savez``.
    """
    field_shape = data.spatial_shape or (data.X.shape[0],)
    save = np.savez_compressed if compressed else np.savez
    save(Path(path), time=data.t, snapshots=data.X.T.reshape((data.t.size, *field_shape)))


def _array_list(names: list[str]) -> str:
    quoted = ", ".join(f"'{name}'" for name in names)
    return f"array {quoted}" if len(names) == 1 else f"arrays {quoted}"
