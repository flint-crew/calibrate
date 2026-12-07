# Calibrate

[![CI](https://github.com/flint-crew/calibrate/actions/workflows/ci.yml/badge.svg)](https://github.com/flint-crew/calibrate/actions/workflows/ci.yml)

Forked from [André Offringa's MWA data reduction code](https://github.com/ICRAR/mwa-reduce).

If any of this code is used, please cite [Offringa et al. (2016)](https://doi.org/10.1093/mnras/stw310).

Colloquially referred to as `aocalibrate` in Flint.

Note that [MWA Hyperdrive](https://github.com/MWATelescope/mwa_hyperdrive) is a more modern, and well-supported implementation of these algorithems.

## Provenance

This code was copied from [ICRAR/mwa-reduce](https://github.com/ICRAR/mwa-reduce), written by André Offringa with contributions from Marcin Sokolowski, Natasha Hurley-Walker, Paul Hancock, Tim Galvin and others. The first commit here (`146fc39`, Emil Lenc, 2021) is that copy, without its history. The upstream history up to [`90b202d`](https://github.com/ICRAR/mwa-reduce/commit/90b202d2d6cc5ee25e7f18dd1fecc8c6bfebe3d3) (March 2021, the last upstream commit before the copy) has since been merged into this repository's history, so `git log 90b202d` shows it.

The copied files do not all come from the same upstream version: `calibrator.cpp`, `calibrationmethod.cpp` and `solutionapplier.h` match upstream from around 2015 (`83f8275`), `predicter` and `mspredicter` from October 2018, and `model/` from later upstream code. Later upstream commits have not been merged; fixes from them are ported individually.

## Installation

### Prerequisites

- **C++20 compiler** (g++ 10 or newer recommended); C++17 is enough with casacore older than 3.6
- **CASA (Common Astronomy Software Applications)** libraries
- **GSL (GNU Scientific Library)**
- **Boost libraries**

### Quick Build

```bash
# Create build directory
mkdir -p build
cd build

# Configure and build
cmake ../
make

# Install (optional)
sudo make install
```

### Optimising for a CPU

By default the programs are built for the compiler's default target, so they
run on any machine of that architecture. To optimise for a particular CPU, set
`TARGET_CPU`, which is passed to the compiler as `-march`:

```bash
cmake ../ -DTARGET_CPU=native      # only runs on CPUs like the build machine
cmake ../ -DTARGET_CPU=x86-64-v3   # any x86-64 CPU with AVX2
```

Other compiler flags can be given with `-DCMAKE_CXX_FLAGS=...`.

### Custom Casacore Location

If casacore is not in standard system locations:

```bash
cmake ../ -DCMAKE_PREFIX_PATH=/path/to/casacore
```

**Example for conda:**
```bash
cmake ../ -DCMAKE_PREFIX_PATH=$HOME/miniforge3/envs/casacore
```

### Clean Rebuild

```bash
cd build
rm -rf *
cmake ../
make
```

### Troubleshooting

- **CASA libraries not found**: Use `-DCMAKE_PREFIX_PATH=/path/to/casacore`
- **GSL/Boost not found**: Install via package manager (`apt-get`, `brew`, etc.)
- **Build errors**: Ensure casacore is installed; CI builds against Ubuntu's `casacore-dev` (3.5) and conda-forge's casacore (3.8)

## Usage

These tools perform "MitchCal":

> a direction-independent full-polarization self-calibration. This is performed with the mitchcal tool, which is the authors’ custom implementation of the algorithm described by Mitchell et al. (2008)

By default a single time-step, frequency dependent solution is computed, which is suitable for a bandpass calibration. `-t` gives one solution per group of timesteps and `-ch` one solution per block of channels.

Visibilities are weighted by WEIGHT_SPECTRUM if it is filled, otherwise by WEIGHT; SIGMA_SPECTRUM and SIGMA (as 1/sigma^2) are used only when there is no WEIGHT column. `-weightcolumn` selects a column explicitly.

The CLI hooks are:

```bash
calibrate
# Usage: calibrate [-p <phases.txt> <gains.txt>] [-refmode <0|1|2>] [-minuv <min uvw dist in m>] [-maxuv <max uvw dist in m>] [-startscan <scan>] [-endscan <scan>] [-a <min-accuracy> <stop-accuracy>] [-i <niter>] [-j <threads>] [-m <model>] [-scalar] [-diag] [-rhs <rhs solutions>] [-rotation] [-t timesteps] [-ch <channels per solution>] [-interval <start timestep> <end timestep>] [-absmem <memory in GB>] [-datacolumn <name>] [-weightcolumn <name>] [-quiet] <measurementset.ms> <solutions.bin>
#
# This will calculate "static" phase offsets for all stations. It produces approximate least-squares solutions.
# The algorithm is described by Offringa et al. (2016), MNRAS 458, 1057, doi:10.1093/mnras/stw310; please cite it when using this program.
# refmode=0 process all baselines; =1 only include baselines to reference antenna; =2 exclude baselines to reference antenna.
# rhs: accepted for compatibility, but has no effect.
# ch: solve one solution per block of this many channels (default 1: every channel).
# interval: only use timesteps start to end-1 of the measurement set (counting from 0).
# absmem: memory to plan for in GB, instead of the machine's physical memory.
# weightcolumn: WEIGHT_SPECTRUM, WEIGHT, SIGMA_SPECTRUM or SIGMA (SIGMA columns are used as 1/sigma^2). Default: WEIGHT_SPECTRUM if it has values, otherwise WEIGHT.
```

```bash
applysolutions
# Usage: applysolutions [-datacolumn <name>] [-gflag <solutions-flag-file.txt>] [-startscan <scan>] [-endscan <scan>] [-interval <start timestep> <end timestep>] [-copy/-nocopy] [-s xx xy yx yy] <ms> <gains-bin-file>
# Will apply the found solution matrices.
# Options:
#   -copy/-nocopy Don't(/do) alter the original DATA column but store the corrected data in the CORRECTED_DATA (this is std CASA behaviour)
#     default: -copy
#   -interval Only correct timesteps start to end-1 (counting from 0), as calibrate -interval
# Solutions for blocks of channels (calibrate -ch) are applied to every channel of their block.
```

```bash
addmodel
# Usage: addmodel [-usemodelcol] [-datacolumn <COLUMN>] [-m <a|s|c|z>] [-n <σ>] [-j <threads>] <model> <ms>
# Modify visibilities using a model. If -usemodelcol is specified then the MODEL_DATA column is used as the source model otherwise the specified component model file is used. The modification to use is defined with the mode switch(-m) where a=add model to visibilities (default), s=subtract model from visibilities, c=copy model to visibilities, z=zero visibilities.
# -j sets the number of threads that predict the model (default: the number of CPUs the process may run on).
```
## Testing

The `tests/` directory holds a pytest suite that runs the built programs on
small measurement sets with known Jones matrices, using Flint's test data and
command lines. It needs `python-casacore>=3.6`, `numpy>=2` and `pytest`:

```bash
pip install "python-casacore>=3.6" "numpy>=2" pytest
pytest                                   # uses ./build, or $PATH
CALIBRATE_BIN_DIR=/path/to/build pytest  # a specific build
```

Setting `BASELINE_BIN_DIR` to a build of `main` also runs the regression tests,
which check that every existing option still gives byte-identical output. See
[`tests/README.md`](tests/README.md) for details.

## Code style

The C++ code is formatted with clang-format, in Google style (see
[`.clang-format`](.clang-format)). [pre-commit](https://pre-commit.com) runs it,
together with the checks for the Python tests, and CI fails if a file is not
formatted:

```bash
pip install pre-commit
pre-commit install          # format the files of every commit
pre-commit run --all-files  # or format everything now
```

One commit reformatted all the C++ code. To leave it out of `git blame`:

```bash
git config blame.ignoreRevsFile .git-blame-ignore-revs
```
