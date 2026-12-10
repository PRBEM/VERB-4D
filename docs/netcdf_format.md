<!--
SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
SPDX-FileContributor: Bernhard Haas

SPDX-License-Identifier: BSD-3-Clause
-->

# VERB-4D NetCDF format, version 1

This file defines the NetCDF files that verb4dpy writes as solver input and that the solver writes as output, selected with `io_method = netcdf` in `parameters.ini`. The same text is in both repositories (`verb-4d/docs/netcdf_format.md` and `verb4dpy/docs/netcdf_format.md`); a change is made in both, in the same merge requests.

The `binary` (`.pltb`) and `ascii` (`.plt`) formats stay as they are. The solver keeps reading them.

Decided on 2026-11-22 (phase N0 of `verb4d_netcdf_plan.md` in verb4dpy).

## Decisions

| Topic | Decision |
|---|---|
| Input files | One `.nc` file for each file that is a `.pltb` today (layout *single*). The `.tab` and `.lst` files stay and list `.nc` files. With layout *series*, one `.nc` file holds all records of a Kp- or time-dependent quantity, and the `.lst` lines name the file and a record. |
| Output | One file `PSD.nc` with an unlimited `time` dimension, created by verb4dpy without records. The solver appends a record at every output step. |
| Data type | `double` for all data and coordinates. |
| Compression | zlib level 1 with the shuffle filter, for every data variable. Level 4 was measured and gives no gain. Coordinate variables are not compressed. |
| Rounding | Every data variable is rounded to 23 significant mantissa bits with BitRound quantization (`nc_def_var_quantize`, netcdf-c 4.9.0 or newer), the precision of a float32: a value changes by at most 2^-24 (about 6e-8) relative, and the range of `double` is kept (no underflow of values below 1e-38). Coordinate variables (`P`, `R`, `V`, `K`, `time`, `kp10`) are not rounded. Converting `binary` inputs to `netcdf` changes values by this rounding only. Decided on 2026-12-10: it halves the files of a 4-day radiation belt run (`PSD.nc` 62.7 MB to 29.0 MB, the inputs 121 MB to 60 MB) and moves its PSD by up to 9.6e-7 of the maximum of each (P, R) slice, and readers need no change. |
| C++ library | netcdf-c (C API) with a small RAII wrapper in the solver, built when the CMake option `NETCDF_IO` is ON. netcdf-cxx4 is not used. |
| Array order | `(P, R, V, K)`, last index fastest: the order of `Matrix4D` in memory, of `.pltb` files and of numpy arrays in verb4dpy. Neither side transposes. |
| Times | `seconds since 1970-01-01T00:00:00Z` (CF convention), in the files this format defines. The `.lst` files and `parameters.ini` have ISO 8601 times (`YYYY-MM-DDTHH:MM:SSZ`) or Matlab datenums. |

## General rules

- File format: netCDF-4 (HDF5 based), `NC_NETCDF4`. Not the netCDF-4 classic model, so that later versions can use groups and new types.
- Byte order: native. Every data variable is written in full; there is no `_FillValue` attribute and no missing value.
- Rounding: a writer defines every data variable with BitRound quantization to 23 significant bits (netcdf-c: `nc_def_var_quantize(ncid, varid, NC_QUANTIZE_BITROUND, 23)`; netCDF4-python: `significant_digits=23, quantize_mode="BitRound"`, which counts bits in this mode). netcdf-c stores the setting with the variable (attribute `_QuantizeBitRoundNumberOfSignificantBits`) and also rounds the records written after the file is reopened, such as the solver's records of `PSD.nc`. A reader does nothing: the values are ordinary doubles.
- Global attributes, in every file:

  | Attribute | Type | Content |
  |---|---|---|
  | `format_version` | int | `1` |
  | `Conventions` | string | `CF-1.10` |
  | `producer` | string | program and version, e.g. `verb4dpy 2.0.0` or `VERB-4D <git describe>` |
  | `creation_time` | string | ISO 8601, UTC, e.g. `2026-11-22T10:09:00Z` |
  | `layout` | string | `single`, `series` (input files) or `output` (`PSD.nc`) |
  | `simulation_name` | string | optional |

- Reading. A reader checks, in this order, and stops with a message that names the file:
  1. The file has a `format_version` attribute, otherwise "not a VERB-4D NetCDF file".
  2. `format_version` is a version it supports, otherwise "file has format_version N, this program supports 1".
  3. The `layout` is one it supports there: `single` or `series` for an input, depending on the `.lst` line (see the `series` section). A reader that doesn't support `series` files says so.
  4. The dimensions of the data variable have the names and sizes the reader expects (the grid sizes from `grid.nc`). `.pltb` files have a size header that the solver doesn't check; NetCDF files are checked.

## Grid: `grid.nc`

The grid is stored as four 1D coordinate variables. verb4dpy builds the grid as `np.meshgrid(P, R, V, K, indexing="ij")`, so the 1D axes lose nothing. The solver builds its 4D grid matrices from them.

| Dimension | Coordinate variable | `long_name` | `units` |
|---|---|---|---|
| `P` | `P(P)` | magnetic local time angle | `rad` |
| `R` | `R(R)` | radial distance | `R_E` |
| `V` | `V(V)` | modified first adiabatic invariant, V = mu (K + K_shift)^2 | to be confirmed |
| `K` | `K(K)` | second adiabatic invariant | `G^0.5 R_E` |

A dimension of size 1 stays in the file (for example `P` in a 1D radial diffusion run).

The solver reads `grid.nc` when `io_method = netcdf`. With other io methods, the order stays as today (`grid.pltb`, then `grid.plt`).

## Input files, layout `single`

Each file holds one data variable, with the dimensions of its quantity in the table below. The file also holds the coordinate variables of these dimensions, copied from `grid.nc`, and nothing else.

The data variable is named after the file: the file name without the `_kp=…` or `_t=…` suffix and without `.nc`, for example `DVV_chorus` in `dif_local/DVV_chorus_kp=63.nc`, `vr` in `vx/vr_t=20170907120000.nc` or `loss_losscone` in `loss_losscone.nc`. The variable name is therefore not the quantity's name in the table: one file can be listed under several quantities (`loss_losscone` under `Losses_local` and `Losses_radial`), and verb4dpy names its files after the model that made them. The solver reads the file's single data variable, whatever its name: it is the one variable that is not a coordinate variable. It checks the dimensions of that variable and that its coordinates equal the grid (relative difference below `1e-12`).

The file name is the `.pltb` name with `.nc` instead, for example `vx/vp_t=20170907120000.nc`. The solver reads the format from the extension, as it does for `.plt` and `.pltb` in `.tab` and `.lst` files. When there is no `.tab`, the solver reads `<name>.nc` (for example `DVV.nc`) when `io_method = netcdf`.

| Variable | Read by (`ReadInitialData.cpp`) | Dimensions | `long_name` |
|---|---|---|---|
| `Lstar` | `Lstar.tab` / `Lstar` | `P, R, V, K` | L* |
| `PSD0` | `initial_PSD` (`PSD0`) | `P, R, V, K` | initial phase space density |
| `DLL` | `DLL.tab` / `DLL` | `P, R, V, K` | radial diffusion coefficient |
| `DVV` | `DVV.tab` / `DVV` | `P, R, V, K` | local diffusion coefficient in V |
| `DKK` | `DKK.tab` / `DKK` | `P, R, V, K` | local diffusion coefficient in K |
| `DVK` | `DVK.tab` / `DVK` | `P, R, V, K` | mixed local diffusion coefficient |
| `VP` | `VP.tab` / `VP` | `P, R, V, K` | drift velocity in P |
| `VR` | `VR.tab` / `VR` | `P, R, V, K` | drift velocity in R |
| `VV` | `VV.tab` / `VV` | `P, R, V, K` | drift velocity in V |
| `G_local` | `G_local.tab` / `G_local` | `P, R, V, K` | Jacobian for local diffusion |
| `G_radial` | `G_radial.tab` / `G_radial` | `P, R, V, K` | Jacobian for radial diffusion |
| `G_conv` | `G_conv.tab` / `G_conv` | `P, R, V, K` | Jacobian for convection |
| `Sources` | `Sources.tab` / `Sources` | `P, R, V, K` | sources |
| `SaturationDensity` | `SaturationDensity` | `P, R, V, K` | saturation density |
| `SaturationTimescale` | `SaturationTimescale` | `P, R, V, K` | saturation timescale |
| `Losses_local` | `Losses.tab`, `Losses_local.tab` / `Losses_losscone` | `P, R, V, K` | losses during local diffusion |
| `Losses_radial` | `Losses_radial.tab` | `P, R, V, K` | losses during radial diffusion |
| `Losses_conv` | `Losses_conv.tab` | `P, R, V, K` | losses during convection |
| `Rl_BC`, `Ru_BC`, `Ll_BC`, `Lu_BC` | `*_BC.tab` / `*_BC` | `P, V, K` | lower and upper boundary condition in R and L |
| `Vl_BC`, `Vu_BC` | `*_BC.tab` / `*_BC` | `P, R, K` | lower and upper boundary condition in V |
| `Kl_BC`, `Ku_BC` | `*_BC.tab` / `*_BC` | `P, R, V` | lower and upper boundary condition in K |
| data assimilation (`da_*` files) | `satellite_data.lst` (`DataAssimilation.cpp`, with `DATA_ASSIMILATION`) | `P, R, V, K` | satellite data on the model grid |

Every data variable gets a `units` and a `long_name` attribute with the unit the solver expects today (the same values as in `.pltb`) once the review of this spec has filled them in. Until then verb4dpy writes neither, and a reader of version 1 doesn't require them.

Chunking: one chunk for the whole variable.

`parameters.ini`, `BC.ini`, `.tab` and `.lst` files stay text files, unchanged.

## Input files, layout `series`

A `series` file holds all records of one Kp- or time-dependent quantity, for example the drift velocity `vp` for every Kp value, instead of one `single` file per record. It belongs to `format_version` 1, so that adding it doesn't change the format. A solver that reads only `single` files stops with a clear message when it finds a `series` file (the `layout` check above).

The file holds no schedule. Which record applies from which time on stays in the `.lst` file (see below): the records of a quantity don't depend on the time span or the Kp series of a simulation, so one `series` file can be cached in the global input cache and shared by every simulation with the same grid and settings, while the `.lst`, which does depend on them, is written per simulation. The update times are therefore the same as with `single` files.

| Name | Kind | Content |
|---|---|---|
| `record` | dimension | number of records |
| `<name>(record, ...)` | data variable | the records, with the dimensions of the quantity (table above) after `record`; named like the data variable of a `single` file (`vp`, `DVV_chorus`, `loss_mag_pause`) |
| `P`, `R`, `V`, `K` | coordinate variables | of the dimensions after `record`, as in a `single` file |
| `kp10(record)` | variable, optional | for a Kp-dependent quantity: Kp × 10 of each record (the `_kp=` value of the `single` file names); `long_name = "Kp index times 10"` |
| `time(record)` | variable, optional | for a time-dependent quantity: the time of each record (the `_t=` value of the `single` file names), `seconds since 1970-01-01T00:00:00Z` |

`kp10` and `time` describe the records; the solver doesn't read them. verb4dpy uses them to find the record of a Kp value or time when it writes a `.lst` file. The records are in the order the step computed them; each value is stored once. verb4dpy writes a `series` file record by record while a step computes them, or packs the per-record files of steps that compute them in worker processes (the local diffusion coefficients with Kp or density scaling).

The data variable is the one variable with more than one dimension whose first dimension is `record`. Chunking: one chunk per record, `(1, <sizes of the other dimensions>)`, zlib 1 with shuffle.

The file name is the data variable's name with `.nc`, in the folder where the `single` files would be, for example `vx/vp.nc` instead of `vx/vp_kp=23.nc`, `vx/vp_kp=27.nc`, ….

### `.lst` files with a record column

A line of a `.lst` file that lists data files has an optional third column, the record index (0-based):

```
739382.125	/path/to/vx/vp.nc	3
```

- Two columns: the file is read whole, as today (`.pltb`, `.plt` or a `.nc` file of the layout `single`).
- Three columns: the file is a `series` file and the record with that index is read.

The solver stops with a message naming the file when a `series` file is listed without a record, a `single` file with one, or the record is out of range. The update rule doesn't change: at every time step the entries with `time <= current_time` are taken from the `.lst`, and the last of them is read. The solver keeps a `series` file open once it has read a record from it and reads one record at a time, so its memory use doesn't depend on the number of records.

`.tab` files are unchanged; they list `.lst` files as before. The scale and limit files (`*_scale.lst`, `*.dat`) have no record column.

## Output: `PSD.nc`

verb4dpy creates `PSD.nc` in the output folder before it starts the solver (`run_solver`, overwriting an existing file), with all variables below and no record. The solver opens it and appends one record at every output step, starting with the initial state at `time_first`.

| Name | Kind | Written by | Content |
|---|---|---|---|
| `time` | dimension | verb4dpy | unlimited |
| `P`, `R`, `V`, `K` | dimensions and coordinates | verb4dpy | the grid, as in `grid.nc` |
| `time(time)` | coordinate | verb4dpy, records by the solver | `seconds since 1970-01-01T00:00:00Z`; `standard_name = "time"`, `calendar = "standard"` |
| `PSD(time, P, R, V, K)` | data variable | verb4dpy, records by the solver | phase space density; chunk `(1, nP, nR, nV, nK)`, zlib 1, shuffle |
| `en(R, V, K)` | variable | verb4dpy | energy of the grid points (zlib 1, shuffle) |
| `al(R, K)` | variable | verb4dpy | equatorial pitch angle of the grid points (zlib 1, shuffle) |
| `particle_species` | global attribute | verb4dpy | the name of verb4dpy's `ParticleSpecies`, e.g. `ELECTRON` |
| group `sat_data` | group | verb4dpy | the satellite data of the run at a 5-minute cadence: `time(sat_idx)` (int64, seconds since 1970) and one float32 variable per series (`kp10`, `Dst`, `F10p7`, `IMF_*`, fill value 99999) |

- **Solver checks.** The solver checks `format_version`, `layout = "output"`, the coordinates `P`, `R`, `V`, `K` against the grid (relative 1e-12) and that the file has `time(time)` and `PSD(time, P, R, V, K)`; otherwise it stops with a message that names the file. The variables only verb4dpy writes are not checked.
- **No file, or a file with records.** If `PSD.nc` doesn't exist when the solver starts, or already holds records (of an earlier run), the solver logs a warning and creates the file itself, with the grid, `time` and `PSD` only. This is the case when the solver is started without verb4dpy.

- **Time.** The solver schedules the steps in whole seconds since 1970 (`time_first` and the `.lst` times are ISO 8601 times or Matlab datenums, rounded to the nearest second). The output time is these seconds, written exactly as a double.
- **Sync.** After every record the solver calls `nc_sync`, so a reader can open the file after a crash and see the records up to the last completed step.
- **Crash.** A solver killed while it writes a record can leave an unreadable HDF5 file. That is the known risk of this layout. In phase N3.4, 20 runs killed (SIGKILL) at random times all left a readable file whose records equal the first records of the complete run.
- **Reading during a run.** Not supported: HDF5 file locking can refuse to open a file that is open for writing. verb4dpy reads `PSD.nc` after the solver has finished.
- **Restart.** The solver has no restart. A new run starts from a new `PSD.nc` (verb4dpy writes it again).
- **Threads.** netcdf-c and HDF5 are usually built without thread safety. The records are written by the solver's output thread while the main thread reads time-dependent inputs; one lock in `NetCDFFile.cpp` makes sure only one thread calls netcdf-c at a time.
- **`PSD.lst`** is neither created nor written for `io_method = netcdf`; the times are in the file.
- **`PSD0`**, the initial PSD the solver writes to the output folder, has the format of `PSD0_io_method`, by default `io_method`: `PSD0.nc` for `netcdf`, a file of the layout `single` like the input `PSD0.nc` (data variable `PSD0`), `PSD0.pltb` for `binary`, `PSD0.plt` (with the grid columns) for `ascii`.
- **Other outputs** stay in their old format for `io_method = netcdf`: `lost_conv_PSD_*.pltb` (`SAVE_PSD_LOST_CONV`).


