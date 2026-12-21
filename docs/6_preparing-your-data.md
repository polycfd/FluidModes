# 6. Preparing your data

Pages 1 to 5 used data that were ready for FluidModes. This page shows how to bring your
own data into that form. FluidModes reads **one table** (a CSV or TXT file), **one NumPy
file** (an NPZ file), or **a sequence of PNG images**. Before you record or export data,
check [how fast and how long to record](2_basics.md#sampling) on page 2: no preparation
can repair snapshots that are too far apart or a record that is too short.

| You have … | Read |
|------------|------|
| Time series from probes or sensors | [Tables](#tables-csv-and-txt) |
| Data in NumPy arrays, or large data sets | [NumPy files](#numpy-files-npz) |
| Fields on a grid: simulation output, PIV (particle image velocimetry) vector fields | [Fields on a grid](#fields-on-a-grid) |
| A sequence of camera images | [Image sequences](#image-sequences-png) |
| A video, for example from a high-speed camera | [Videos](#videos) |


## How FluidModes sees your data

As on the previous pages, each snapshot is a list of $n_\mathrm{dof}$ numbers, its
degrees of freedom: probe readings, values at grid points, velocity components, or
pixels ([page 2](2_basics.md#energy), [page 3](3_pod.md#snapshots-and-the-snapshot-matrix)).
Two consequences matter when you prepare your data:

- FluidModes does not know the positions of the degrees of freedom or the distances
  between them; it treats them as a plain list. It keeps only the size of the grid, to
  plot modes as images: the frame size for PNG input, the shape of 2-D fields in an NPZ
  file, and the size given with `--grid-shape` for tables and other NPZ files (see
  [Fields on a grid](#fields-on-a-grid)).
- It treats **all of them equally**: it does not rescale variables and does not weight
  grid points by cell area or volume. The sections below show how to account for that
  when it matters.

The modes are spatial patterns, so the methods need many degrees of freedom. With
$n_\mathrm{dof}$ of them, DMD finds at most $n_\mathrm{dof}$ modes, that is, at most
about $n_\mathrm{dof}/2$ oscillations, and SPOD at most $n_\mathrm{dof}$ modes per
frequency. A single probe signal has only one: POD then gives a single mode whose coefficient is the signal
minus its mean (possibly with the opposite sign), DMD gives a single mode with a real
eigenvalue, while an oscillation needs a pair of modes
([page 4](4_dmd.md#pairs-of-modes)), and SPOD stops with an error. To find the
frequencies of a single signal, apply the Fourier transform of
[page 3](3_pod.md#the-frequency-of-a-coefficient) to the signal itself.


## Tables (CSV and TXT)

A table has one row per snapshot. The first column is the time; every other column is
one degree of freedom. The first row is a header with the column names.

A CSV file separates the values with commas:

```text
time,q1,q2,q3
0.00,1.23,0.45,-0.12
0.01,1.19,0.47,-0.14
0.02,1.15,0.50,-0.16
```

A TXT file contains the same table, separated by spaces or tabs:

```text
time  q1    q2    q3
0.00  1.23  0.45  -0.12
0.01  1.19  0.47  -0.14
0.02  1.15  0.50  -0.16
```

FluidModes decides how to read a table from the end of its file name, in upper or lower
case: `.csv` for comma-separated values, `.txt` for values separated by spaces or tabs.
Other endings, such as `.dat`, are rejected; rename such files to match their content.

FluidModes checks that:

- the header has a name for the time and for at least one further column, and no name is
  empty (the first column is always the time, whatever its name);
- every row has as many values as the header has names, and all values are finite
  numbers (so blank lines and comment lines are not allowed);
- the time values increase strictly from row to row.

The time values can be in any unit. FluidModes reports frequencies in cycles per time
unit and growth rates in 1 per time unit; with time in seconds, these are Hz and 1/s.

### Evenly spaced snapshots

[DMD](4_dmd.md) and [SPOD](5_spod.md) need snapshots that are **evenly spaced** in time.
They use the mean spacing of the $n_t$ time values as the time step,

```math
\Delta t = \frac{t_\mathrm{last} - t_\mathrm{first}}{n_t - 1},
```

and require every time value to lie within $0.01\,\Delta t$ of the even grid
$t_\mathrm{first} + k\,\Delta t$ ($k = 0, 1, \dots, n_t - 1$). This accepts time
columns that were rounded to a few decimals, but rejects missing or irregularly spaced
snapshots. If your snapshots are not
evenly spaced, interpolate them onto an even time grid before using DMD or SPOD.
[POD](3_pod.md) does not use the time values in its calculation and accepts uneven
spacing.


## NumPy files (NPZ)

An NPZ file stores NumPy arrays in binary form; `np.savez` writes it. It is smaller than
a table and much faster to read (see [How much data?](#how-much-data)). FluidModes reads
an NPZ file with exactly two arrays:

- `time`: the $n_t$ time values, with the same meaning as the time column of a table;
- `snapshots`: the data, with time on the first axis. The shape `(n_t, n_dof)` holds one
  value per degree of freedom, like the data columns of a table; the shape
  `(n_t, ny, nx)` holds one 2-D field per snapshot (see
  [Fields on a grid](#fields-on-a-grid)).

```python
import numpy as np

# t: array of n_t time values; q: array of shape (n_t, n_dof)
np.savez("probes.npz", time=t, snapshots=q)
```

```bash
fluidmodes pod probes.npz --output probes_pod
```

FluidModes recognizes NPZ files by the ending `.npz`, in upper or lower case. It checks
that:

- the file holds the arrays `time` and `snapshots` and no others, so that a misspelt
  name, such as `t` instead of `time`, is reported instead of ignored;
- both hold real numbers: integers or floating-point numbers of any precision. Complex
  numbers, booleans, text, and dates are rejected, and so are Python objects, which could
  contain code; FluidModes never runs code from a file;
- `time` is one-dimensional; `snapshots` has as many entries along its first axis as
  `time` has values, and at least one further axis (for a single signal, use the shape
  `(n_t, 1)`);
- all values are finite numbers, and the time values increase strictly.

FluidModes converts all values to double precision. As for tables, the time values can be
in any unit, and DMD and SPOD need [evenly spaced snapshots](#evenly-spaced-snapshots).
Because the file holds the times, `--dt` is not accepted. Files written with
`np.savez_compressed` are read too, but noisy floating-point data often become only
slightly smaller and take longer to read, so `np.savez` is usually the better choice. A
file written with `np.save` (ending `.npy`) holds a single array without time values and
is not accepted.


## Fields on a grid

Simulation output and PIV measurements usually come as fields on a grid, for example an
array of shape `(n_t, ny, nx)` with one 2-D field per snapshot. To use them with
FluidModes, write the array as it is to an NPZ file, or **flatten** each field into one
row of a table.

If your fields are stored in another file format, first load them into NumPy arrays
with a suitable Python package. For example, `scipy.io.loadmat` reads MATLAB `.mat`
files; files saved with MATLAB's `-v7.3` option are HDF5 files and need the h5py package
instead. Both packages are installed along with FluidModes, because PySPOD, which
FluidModes uses for SPOD, needs them. The `prepare_data.py`
scripts of the [cylinder-wake example](../examples/cylinder_wake/prepare_data.py) and the
[turbulent-jet example](../examples/turbulent_jet_spod/prepare_data.py) read one kind
each.

**Check the order of the axes** before you write the file: FluidModes and the code below
expect time on the first axis. MATLAB data often have time on the last axis, which
`np.moveaxis(u, -1, 0)` moves to the front. h5py returns MATLAB arrays with all their
axes in reverse order, the spatial ones included; `np.transpose(u)` reverses them back
to MATLAB's order. If time is not on the first axis, the arrays may still be reshaped
without an error, but each snapshot then mixes values from different times.

### Writing the table

Flattening lists the values of a 2-D or 3-D field one after the other, row by row, with
the last index varying fastest (NumPy's default order). For example, the field with the
rows `[a, b, c]` and `[d, e, f]` becomes `a, b, c, d, e, f`. For an array that holds
all snapshots, `p.reshape(len(t), -1)` flattens every snapshot in this way and gives one
row per snapshot.

**One field per row.** If each row holds one 2-D field, tell FluidModes the size of the
grid with `--grid-shape`, and it plots the modes as images instead of lines. For fields
of 50 rows of 80 points:

```python
import numpy as np

# p: array of shape (n_t, 50, 80); t: array of n_t time values
rows = np.column_stack([t, p.reshape(len(t), -1)])
header = "time," + ",".join(f"q{i + 1}" for i in range(rows.shape[1] - 1))
np.savetxt("pressure.csv", rows, delimiter=",", header=header, comments="")
```

```bash
fluidmodes pod pressure.csv --grid-shape 50 80 --plot-modes 1 2 --output pressure_pod
```

The images show row 0 at the top, as for image frames. If your second axis runs upwards,
for example with increasing $y$, reverse it before writing the table, with
`p = np.flip(p, axis=1)`, so that the images show the flow the right way up.
`--grid-shape` only changes the plots: the results are the same up to round-off.

**Several variables per row.** For several variables at the same points, such as two
velocity components, write them one after the other:

```python
import numpy as np

# u and v: arrays of shape (n_t, ny, nx); t: array of n_t time values
rows = np.column_stack([t, u.reshape(len(t), -1), v.reshape(len(t), -1)])
header = "time," + ",".join(f"q{i + 1}" for i in range(rows.shape[1] - 1))
np.savetxt("velocity.csv", rows, delimiter=",", header=header, comments="")
```

Each row then contains `time`, the `ny × nx` values of `u`, and the `ny × nx` values of
`v`. Without `--grid-shape`, FluidModes plots their modes as lines. Because `u` and `v`
lie on the same grid, `--grid-shape` with twice the number of rows, `2·ny nx`, shows
each mode as one image, `u` above `v`, with a common colour scale; to plot them
separately, see [Turning modes back into fields](#turning-modes-back-into-fields). CSV
files are large: `np.savetxt` writes about 25 characters per value, three times the 8
bytes of a value in an NPZ file.

### Writing an NPZ file

An NPZ file holds the fields as they are. For fields of 50 rows of 80 points:

```python
import numpy as np

# p: array of shape (n_t, 50, 80); t: array of n_t time values
np.savez("pressure.npz", time=t, snapshots=p)
```

```bash
fluidmodes pod pressure.npz --plot-modes 1 2 --output pressure_pod
```

FluidModes flattens each field in the order described above, so the results are the same
as for a table of the same values, up to round-off. From the shape of `snapshots`, it
knows the grid and plots the modes as images without `--grid-shape`; if you give
`--grid-shape` anyway, it must be `50 80`. The images show row 0 at the top, as for the
table: reverse an upward-running second axis first, with `p = np.flip(p, axis=1)`.

For several variables, stack them along a new axis after time:

```python
import numpy as np

# u and v: arrays of shape (n_t, ny, nx); t: array of n_t time values
np.savez("velocity.npz", time=t, snapshots=np.stack([u, v], axis=1))  # shape (n_t, 2, ny, nx)
```

Each snapshot then holds the values of `u` followed by those of `v`, in the same order
as the table above. FluidModes plots the modes of fields with more than two axes as
lines; `--grid-shape` with twice the number of rows, `2·ny nx`, shows each mode as one
image, `u` above `v`, as for the table.

### Looking at your data

Before analyzing a table, look at it ([page 7](7_interpretation.md#2-prepare-and-look-at-your-data)):
plot the time signals at a few points and a snapshot as a field. For the table of
fields of 50 rows of 80 points written above:

```python
import matplotlib.pyplot as plt
import numpy as np

table = np.loadtxt("pressure.csv", delimiter=",", skiprows=1, ndmin=2)
time, values = table[:, 0], table[:, 1:]       # one row per snapshot, one column per point

figure, (signals, field) = plt.subplots(2, 1, figsize=(7, 7), layout="constrained")
for column in (0, values.shape[1] // 2):       # two points: the first and one in the middle
    signals.plot(time, values[:, column], label=f"q{column + 1}")
signals.set_xlabel("time")
signals.legend()
image = field.imshow(values[0].reshape(50, 80))   # the first snapshot as a field
field.set_title("snapshot at the first time")
figure.colorbar(image, ax=field)
figure.savefig("data.png", dpi=150)
```

Look for a clear oscillation, a slow drift, sudden jumps, or regions without data. For
two variables per row, reshape `values[0, :n]` and `values[0, n:]` with `n = ny * nx`.
For an NPZ file, load the arrays with `data = np.load("pressure.npz")` and use
`time = data["time"]` and `values = data["snapshots"].reshape(len(time), -1)` in the code
above.

### Turning modes back into fields

Without `--grid-shape`, FluidModes plots the modes of a table, and of NPZ fields with
more than two axes, as lines over the index of the degree of freedom. To work with them
as fields, for example to plot the `u` and `v` parts of a mode separately, reshape them
with the same ordering:

```python
import matplotlib.pyplot as plt
import numpy as np

# ny, nx: the grid size, in the order used when writing the file
modes = np.load("pod_output/modes.npy")    # column k - 1 is mode k
k = 1                                      # mode number, counting from 1
n = ny * nx
u_mode = modes[:n, k - 1].reshape(ny, nx)  # u part of mode k
v_mode = modes[n:, k - 1].reshape(ny, nx)  # v part of mode k

# Red for positive and blue for negative values, as in FluidModes' plots;
# the two parts one above the other for wide fields, side by side for tall ones:
figure, axes = plt.subplots(2, 1) if nx > ny else plt.subplots(1, 2, figsize=(9, 5))
for axis, part, name in zip(axes, (u_mode, v_mode), ("u", "v")):
    limit = np.abs(part).max()
    image = axis.imshow(part, cmap="RdBu_r", vmin=-limit, vmax=limit)
    axis.set_title(f"{name} part of mode {k}")
    figure.colorbar(image, ax=axis)
figure.savefig("mode_uv.png", dpi=150)
```

For the [PIV example](../examples/experimental_cylinder_piv/), with `ny, nx = 135, 80`,
it gives the figure below. In this data set, the first grid axis runs against the flow:
the cylinder sits at the bottom edge of the images, and the flow goes upwards. The `u`
part, along the flow, has opposite signs on the two sides of the wake's centre line; the
`v` part, across the flow, has the same sign on both sides, as the vortex street pushes
the fluid back and forth across the wake.

![The u and v parts of POD mode 1 of the PIV example](figures/preparing-your-data/piv_pod_mode_1_uv.png)

The same works for DMD modes, `modes[:, k - 1]`, and SPOD modes, `modes[i, :, k - 1]`,
where `i` is the row of the frequency in `eigenvalues.csv`, counting the rows below the
header from 0. Both are complex; plot their real and imaginary parts, for example
`u_mode.real` and `u_mode.imag` ([page 2](2_basics.md#oscillations-as-complex-numbers)).

### Different variables, non-uniform grids, and masks

- **Different variables:** if you combine quantities with different units or very
  different sizes, such as velocity and pressure, the largest values dominate the
  results. Make them comparable first, for example by dividing each variable by a
  reference scale.
- **Non-uniform grids:** every grid point counts equally, so finely resolved regions
  weigh more than coarse ones. For energies that account for the cell sizes, multiply
  the values at each grid point by the square root of its cell area (or volume) before
  writing the file: the energy is a sum of squares, so each square is then weighted by
  the area. Divide the resulting modes (POD, DMD, or SPOD) by the same factors to recover
  their physical shapes.
- **Masked regions:** regions without data, such as the masked area around a body in
  PIV, can be kept at a constant value. A value that does not change in time has no
  fluctuation, so after mean subtraction it does not contribute to POD or SPOD.
  FluidModes rejects NaN values, which PIV software often uses for masked vectors;
  replace them with a constant, for example with `u[np.isnan(u)] = 0.0`. This is only
  right for a mask that is the same in every snapshot. Vectors missing in individual
  snapshots, for example after outlier removal, should be interpolated from their
  neighbours instead: a constant there would create fluctuations that are not in the
  flow.


## Image sequences (PNG)

Pass one PNG file per snapshot. Each file must be an **8-bit grayscale PNG**, which the
Pillow imaging library opens in mode `L`. Grayscale PNGs with 2 or 4 bits per pixel are
accepted too: Pillow spreads their levels over the range 0 to 255 (for 2 bits: 0, 85,
170, 255). Other PNG types, such as 1-bit black-and-white, colour, palette, 16-bit, or
grayscale-with-alpha images, are rejected. All frames must have the same size. Each
pixel is one degree of freedom, and the pixel values (0 to 255) are analyzed as they
are, without normalization.

FluidModes sorts the frames by file name in natural order (`frame_2.png` before
`frame_10.png`), whatever order they are given in. PNG files carry no time information,
so `--dt` is required: snapshot $k$, counting from 0, gets the time $t_k = k\,\Delta t$,
with $\Delta t$ given by `--dt`.

```bash
fluidmodes pod frames/*.png --dt 0.001 --output pod_output
```

`--dt` is only accepted for PNG input, `--grid-shape` only for tables and NPZ files, and
different kinds of input cannot be mixed in one analysis. The mode plots of image data
are shown as images, in the orientation of the input frames. To work with `modes.npy`
yourself, reshape mode `k` with `modes[:, k - 1].reshape(height, width)`, where `height`
and `width` are the frame size in pixels.

### Converting images

**Colour images** can be converted to grayscale with Pillow, which keeps the brightness
(luma) of each pixel:

```python
from pathlib import Path

from PIL import Image

target = Path("frames")
target.mkdir()
for path in Path("colour").glob("*.png"):
    Image.open(path).convert("L").save(target / path.name)
```

**16-bit images**, for example 12-bit camera data stored as 16-bit TIFF files, must be
scaled to the range 0 to 255. Use **one scaling for all frames**: scaling each frame
separately would change the brightness from frame to frame and create fluctuations that
are not in the flow.

```python
from pathlib import Path

import numpy as np
from PIL import Image

sources = list(Path("raw").glob("*.tif"))
target = Path("frames")
target.mkdir()

# One scaling for all frames: find the overall darkest and brightest value first.
low = min(np.asarray(Image.open(path)).min() for path in sources)
high = max(np.asarray(Image.open(path)).max() for path in sources)

for path in sources:
    values = np.asarray(Image.open(path), dtype=float)
    scaled = np.rint(255.0 * (values - low) / (high - low)).astype(np.uint8)
    Image.fromarray(scaled).save(target / f"{path.stem}.png")
```

Both snippets keep the original file names, so FluidModes puts the converted frames in
the same natural order as the originals.


## Videos

[FFmpeg](https://ffmpeg.org) extracts the frames of a video as 8-bit grayscale PNG files
that FluidModes can read directly:

```bash
mkdir frames
ffmpeg -i video.mp4 -vf format=gray frames/frame_%05d.png
```

`format=gray` keeps the brightness (luma) of each pixel, and `frame_%05d.png` numbers the
files `frame_00001.png`, `frame_00002.png`, ….

**Extract into a new, empty folder every time.** FFmpeg overwrites existing files of the
same name without asking and leaves all other files in place. A second extraction into
the same folder can therefore leave frames of the first one behind, and FluidModes would
analyze both together.

### The time step

The time step is one over the frame rate **at which the video was recorded**. Check the
frame rate stored in the file with

```bash
ffprobe -v error -select_streams v:0 -show_entries stream=r_frame_rate -of default=noprint_wrappers=1 video.mp4
```

**High-speed videos are often stored with a playback frame rate**, such as 30 frames per
second, rather than the recording rate, such as 10 000 frames per second. Then the frame
rate in the file is not the one you need: take the recording rate from the camera
settings. For a recording at 10 000 frames per second:

```bash
fluidmodes pod frames/*.png --dt 0.0001 --output pod_output
```

### Selecting what to analyze

Videos quickly produce a lot of data. These options reduce it while extracting:

```bash
mkdir frames_window
ffmpeg -ss 2.5 -i video.mp4 -t 1.0 -vf "crop=400:300:100:50,scale=200:-2,format=gray" frames_window/frame_%05d.png
```

- `-ss 2.5 -t 1.0`: start at 2.5 s and extract 1.0 s of the video. These times are
  measured in the video's own playback time.
- `crop=400:300:100:50`: keep a region 400 pixels wide and 300 pixels high, whose
  top-left corner is 100 pixels from the left and 50 pixels from the top.
- `scale=200:-2`: reduce the width to 200 pixels; `-2` chooses a height that keeps the
  aspect ratio (rounded to an even number).

To keep only every 5th frame:

```bash
mkdir frames_every_5th
ffmpeg -i video.mp4 -vf "select='not(mod(n\,5))',format=gray" -fps_mode passthrough frames_every_5th/frame_%05d.png
```

The time step is then 5 times the original one. The option `-fps_mode` needs FFmpeg 5.1
or later; older versions use `-vsync passthrough` instead.

Keeping every 5th frame also lowers the Nyquist frequency by a factor of 5.
Oscillations between the new and the original Nyquist frequency then appear at false,
lower frequencies ([aliasing](2_basics.md#sampling)). Skip frames only if the flow has
no strong oscillations above the new Nyquist frequency, $1/(2 \times 5\,\Delta t)$,
where $\Delta t$ is the original time step.

Lossy video formats such as H.264 (common in `.mp4` files) add compression artefacts,
which appear as small-scale noise in the modes. If your camera can export
uncompressed or losslessly compressed images, prefer those.


## How much data?

The snapshot matrix alone takes 8 bytes per value, that is
$8 \times n_\mathrm{dof} \times n_t$ bytes, and the analyses need several times that
while they run. For example, 2000 frames of $1024 \times 1024$ pixels give about
$2.1 \times 10^9$ values, or about 17 GB, which is more than most computers can handle.
Cropping to the region of interest, reducing the resolution, and analyzing a shorter
time window all reduce this quickly.

**Files.** A table takes about 10 to 25 bytes per value, depending on the number of digits
written (`np.savetxt` writes about 25), and an NPZ file 8 bytes per value in double
precision and 4 in single precision. FluidModes also reads an NPZ file much faster than
a table. The file format does not change the memory that the analyses need, though:
FluidModes converts every value to double precision when it reads the file.

**Single precision** keeps about 7 significant digits of each value. That is enough for
most measurements, but not for small fluctuations about a large mean: at an absolute
pressure of $10^5$ Pa, neighbouring single-precision values are about 0.008 Pa apart, so
a fluctuation of 1 Pa is resolved only to about 1 %. Subtract the mean before saving in
single precision, or keep double precision. Keep `time` in double precision in any case:
it takes little space, and in single precision, evenly spaced times can deviate from the
even grid by more than DMD and SPOD accept. For example, 10 s sampled at 100 kHz deviate
by up to 0.09 time steps, where 0.01 is accepted.

Reading an NPZ file needs at most about twice the memory of the snapshot matrix, less
than the analyses need: 1.5 times for single precision, and twice for fields saved in
Fortran order, such as `np.transpose(u)` of an array read with h5py.

**Next: [7. Interpreting results](7_interpretation.md)**
