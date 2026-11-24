<!--
SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
SPDX-FileContributor: Bernhard Haas

SPDX-License-Identifier: BSD-3-Clause
-->

# VERB-4D times in the solver's text files

This file defines how times and durations are written in the text files the solver reads: `parameters.ini`, the `.lst` file lists and the scale and limit schedules (`*_scale.lst`, `Rpp.dat`, ...). The same text is in both repositories (`verb-4d/docs/time_format.md` and `verb4dpy/docs/time_format.md`); a change is made in both, in the same merge requests. Times inside NetCDF files are numbers, `seconds since 1970-01-01T00:00:00Z` (`netcdf_format.md`).

Decided on 2026-11-23 (`verb4d_time_format_plan.md` in verb4dpy).

## Times

A time is an ISO 8601 UTC string, exactly `YYYY-MM-DDTHH:MM:SSZ`, for example `2017-09-07T12:15:00Z`: always with seconds and the `Z`, no time zone offset, no fractions of a second. Any other spelling is an error that names the file, the line and the value.

The solver still reads MATLAB datenums (days since the year 0, `736945.5104166667`), the format of files written before. Each time field is read on its own: a field that contains `-` or `T` is read as ISO 8601, any other field as a datenum. One file may mix both.

The solver computes in whole seconds since 1970-01-01 UTC, so a datenum is rounded to the nearest second when it is read. A datenum with 6 decimals is exact to 0.04 s; with 4 decimals (`time_first` of older verb4dpy) to 4.3 s.

## parameters.ini

| Key | Value | Default |
|---|---|---|
| `time_first` | Start time: ISO 8601 or datenum. | datenum 0 |
| `time_step_seconds` | Time step, whole seconds, at least 1. | 3600 |
| `time_total_seconds` | Length of the run, whole seconds; a multiple of the time step. | 345600 (4 days) |
| `time_output_seconds` | Interval between outputs, whole seconds; a multiple of the time step. | every step |
| `diffusion_sub_time_step_seconds` | Sub time step of the diffusion, whole seconds. | the time step |

A `*_seconds` value may be written `900` or `900.0`; `900.5` is an error. A duration that is not a multiple of the time step stops the solver at startup, with both values in the message.

The old keys in days are still read: `time_step`, `time_total`, `time_output`, `diffusion_sub_time_step`. Their values are rounded to the nearest second, and the numbers of steps are rounded as before (`round(time_total / time_step)`). A file that sets the old and the new key of one quantity (for example `time_step` and `time_step_seconds`) is rejected. `parameters_da.ini` (data assimilation) stays in days: `time_step`, `correlation_time`.

Example:

    time_first = 2017-09-07T12:00:00Z
    time_total_seconds = 86400
    time_step_seconds = 900
    time_output_seconds = 900
    diffusion_sub_time_step_seconds = 900

The same in the old format, which gives the same run:

    time_first = 736945.5000000000
    time_total = 1.0000000000
    time_step = 0.0104166667
    time_output = 0.0104166667
    diffusion_sub_time_step = 0.0104166667

## .lst files and schedules

The first column of every line is a time. The rest of the line is unchanged:

| File | Line |
|---|---|
| file list | `time path`, for example `2017-09-07T12:15:00Z  vx/vp_t=20170907121500.pltb` |
| file list with a `series` file | `time path record`, for example `2017-09-07T12:15:00Z  dif/DVV.nc  7` |
| scale or limit schedule | `time value`, for example `2017-09-07T12:15:00Z  4.08` |

Columns are separated by white space. Empty lines are skipped. An entry is applied at the first time step whose time is at or after the entry's time.

## Step times

Step `it` (from `it_first`, default 1) is at `time_first + it · time_step`, in whole seconds; the initial state is at `time_first`. So the step and output times are exact. `PSD.nc` stores these seconds. `PSD.lst` and the `.plt` header still hold the time as a datenum with 5 decimals.

## Versions

- **Solver:** reads ISO 8601 times and the `*_seconds` keys from the branch `time-format` on (commit `56da3f6`). Neither the solver nor verb4dpy checks this. An older solver doesn't stop with a clear error on the new files; from its code (`3da147e`, not run): it reads `time_first = 2017-09-07T12:00:00Z` as 2017, takes the line `time_step_seconds = 900` for `time_step` (it matches keys that a line contains) as 900 days, and reads a `.lst` time as 2017 followed by the rest of the time as the path.
- **verb4dpy:** writes ISO 8601 times and the `*_seconds` keys from step T4.3 of the plan on, and reads both formats back (`verb4dpy.io.solver_time`). The environment variable `VERB4D_SOLVER_TIME_FORMAT=datenum` makes it write the old format, with 10 decimals so that the times round to the same seconds; the snapshot tests use it (`--time_format=datenum`) to keep the solver's datenum reader tested.
- **Old simulation folders** (datenums and days) still run with the new solver and still load in verb4dpy. Their results may move by one or two time steps against the solver before, because the times are rounded to whole seconds; see `CHANGELOG.md` of verb4dpy.
