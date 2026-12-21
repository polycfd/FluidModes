# FluidModes

<a href="https://github.com/polycfd/FluidModes/actions/workflows/tests.yml"><img src="https://github.com/polycfd/FluidModes/actions/workflows/tests.yml/badge.svg" alt="Tests"></a>
<a href="LICENSE"><img src="https://img.shields.io/badge/License-MIT-blue.svg" alt="License: MIT"></a>


FluidModes is a command-line tool for modal analysis of time-resolved fluid-flow data
from simulations and experiments. It reads a table of snapshots (CSV or TXT), a NumPy
file (NPZ), or a sequence of grayscale PNG images and offers three methods:

| Method | Question it answers |
|--------|---------------------|
| [Proper orthogonal decomposition (POD)](docs/3_pod.md) | Which spatial patterns carry the most energy? |
| [Dynamic mode decomposition (DMD)](docs/4_dmd.md) | Which patterns oscillate, at which frequencies, and do they grow or decay? |
| [Spectral proper orthogonal decomposition (SPOD)](docs/5_spod.md) | At each frequency, which structures carry the most energy? |

POD is computed with NumPy's singular value decomposition, DMD with the exact DMD of
[PyDMD](https://github.com/PyDMD/PyDMD), and SPOD with the batch SPOD of
[PySPOD](https://github.com/MathEXLab/PySPOD). Each run writes its results as CSV and
NumPy files, and plots them.

## Documentation

Read the pages in this order; each builds on the ones before it.

1. [Getting started](docs/1_getting-started.md): installation, and a first example with
   all three methods
2. [Basics](docs/2_basics.md): oscillations, energy, waves, complex numbers, growth and
   decay, and sampling
3. [POD](docs/3_pod.md): proper orthogonal decomposition
4. [DMD](docs/4_dmd.md): dynamic mode decomposition
5. [SPOD](docs/5_spod.md): spectral proper orthogonal decomposition
6. [Preparing your data](docs/6_preparing-your-data.md): tables, NumPy files, fields on a
   grid, image sequences, and videos
7. [Interpreting results](docs/7_interpretation.md): choosing a method, a workflow for
   your own data, checking the results, and a worked example on measured data

Every command lists its options with `--help`, for example `fluidmodes pod --help`.

## Installation

FluidModes requires Python 3.10 or later. Download it and install it in a virtual
environment:

```bash
git clone https://github.com/polycfd/FluidModes.git
cd FluidModes
python -m venv .venv
source .venv/bin/activate          # on Windows: .venv\Scripts\activate
python -m pip install .
```

[Getting started](docs/1_getting-started.md#installation) explains these steps. To run
the tests or change the code, install it with `python -m pip install -e ".[dev]"`
instead.

## Verification

The test suite checks POD, DMD, and SPOD against manufactured datasets with known
content: POD recovers prescribed energy fractions; DMD recovers prescribed eigenvalues,
frequencies, and growth rates; and SPOD recovers prescribed spectral peaks and spatial
modes. Run the tests with `python -m pytest`.

## Validation examples

Each example analyzes public data with the FluidModes command line and compares the
results with an independent calculation that does not use FluidModes:

- [Cylinder wake](examples/cylinder_wake/): POD and DMD of the vorticity of a simulated
  cylinder wake at `Re = 100`, compared with NumPy.
- [Turbulent jet](examples/turbulent_jet_spod/): SPOD of the pressure of a Mach 0.9
  turbulent jet from a large-eddy simulation, compared with a NumPy implementation of
  SPOD.
- [Experimental cylinder wake](examples/experimental_cylinder_piv/): POD and DMD of
  2,000 PIV snapshots of the two velocity components behind a cylinder at `Re = 413`,
  compared with NumPy. The rank-12 DMD contains an oscillating pair at `0.897 Hz`,
  close to the published vortex-shedding frequency of `0.889 Hz`.

In all three, FluidModes and the independent calculation agree to round-off.

## Author

[Fabian Denner](https://www.polymtl.ca/expertises/en/denner-fabian)

## License

FluidModes is released under the [MIT License](LICENSE).
