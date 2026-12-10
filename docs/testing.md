<!--
SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
SPDX-FileContributor: Bernhard Haas

SPDX-License-Identifier: BSD-3-Clause
-->

# Testing the solver

## Rule: old inputs keep working

An input folder (`parameters.ini` plus its input files) made for an earlier solver version must still run. The solver keeps accepting every key, value and file format it accepts today, with the same units and defaults. New formats are added next to the old ones.

The results of an old input folder must stay practically the same. Small differences from rounding are accepted, for example an input update or an output coming one or two time steps earlier or later when old times are rounded to whole seconds.

## Snapshot tests in verb4dpy

The solver is tested through verb4dpy's snapshot tests (`tests/snapshots/` in verb4dpy). Each test sets up a simulation with verb4dpy, runs the solver and compares the last PSD record with a stored reference:

    max |PSD - PSD_reference| / max PSD_reference < 1e-10

The references are in the Hugging Face dataset `spsw/verb4d-py-test-data` (`bash download_data.sh test-data` in verb4dpy).

The 10 tests marked `basic` cover 1D radial diffusion, 2D convection, 2D local diffusion, 3D radiation belts, 4D convection and diffusion, 4D with T89 magnetic field, 4D with Weimer electric field, 4D ring current lifetimes, the plasmasphere, and protons.

The snapshot tests run the solver built with `FAST_CONVECTION=ON` and `LU_CACHING=ON` (the package defaults).

### Input formats

The snapshot tests only exercise the formats verb4dpy writes. The pytest option `--io_method=binary|netcdf` (default `binary`) selects the format of the solver inputs and output; both compare with the same references. As long as verb4dpy can write `binary` (`.pltb`) inputs, the snapshots are run with both.

verb4dpy writes ISO 8601 times and durations in seconds (`time_first = 2017-09-07T12:00:00Z`, `time_step_seconds`, ISO times in the `.lst` files). The solver still reads datenums and durations in days, and to keep that reader tested, the pytest option `--time_format=iso|datenum` (default `iso`) makes verb4dpy write the old format: datenums and durations in days with 10 decimals (`time_first = 736945.5000000000`, `time_step = 0.0104166667`), which the solver rounds to the same whole seconds. Both formats compare with the same references. The two options combine (`binary`/`netcdf` × `iso`/`datenum`).

### Running them

From the verb4dpy checkout, with the solver built in `../verb-4d/build` (`-DNETCDF_IO=ON` for `netcdf`):

    VERB4D_DATA_DIR=$PWD .venv/bin/pytest -q -m basic tests/snapshots \
      --solver_exec_path_fast_convection=../verb-4d/build/VERB4D_Solver --io_method=binary
    # the same with --io_method=netcdf, and both with --time_format=datenum

### CI

verb4dpy's GitLab CI installs the solver package from the ref in `VERB4D_SOLVER_REF` (default `main`, built with `FAST_CONVECTION=ON`) and runs all snapshot tests that don't need the GFZ data server. To test a solver merge request, run the verb4dpy pipeline with `VERB4D_SOLVER_REF` set to the solver branch. Merge the solver MR only when that pipeline passes.

The CI builds the solver without `NETCDF_IO` (the CI image has no netcdf-c), so it runs `binary` only. Run the `netcdf` snapshots locally before merging a change that touches NetCDF IO.

### When results change

A solver change that changes results needs new references: re-record them in verb4dpy with `--renew_solution` in the verb4dpy commit that pins the new solver, and say why in that commit.

## Not tested

These parts are kept in the solver but have no automated test:

- ASCII input and output (`io_method = ascii`, `.plt` files)
- `DATA_ASSIMILATION`, `DATA_ASSIMILATION_DEBUG`
- `USE_PPFV`
- `SAVE_PSD_LOST_CONV`
- A build without `LU_CACHING`
- Builds on Windows and macOS

## C++ unit tests

C++ parts get unit tests when a change needs them, that is, when the snapshot tests can't reach what changed. They are plain programs without a framework (a failed check prints its line, the program exits non-zero), registered with CTest when the solver is configured with `-DBUILD_TESTING=ON` (default `OFF`, so the normal and the pip package builds don't change):

    cmake -S . -B build -DBUILD_TESTING=ON
    cmake --build build
    ctest --test-dir build --output-on-failure

- `test/test_custom_date.cpp`: `CustomDate`: ISO 8601 parsing and writing, invalid strings, datenum rounding, leap years, month and year boundaries (every day 1600–2400), `add_month`, `to_bom`, `to_eom`.

The tests are not run in CI yet.
