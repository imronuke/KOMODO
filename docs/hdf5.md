---
title: %HDF5
theme: _config.yml
filename: hdf5
---

# %HDF5 Card

This card writes the reactor state to an HDF5 file for post-processing, for example with Python (`h5py`). KOMODO must be built with the CMake option `HDF5_OUTPUT=ON` (the default); otherwise the card stops the run with an error.

All lines are optional and may be given in any order. Keywords are not case-sensitive.

| `%HDF5` | Variable | Description | Remark |
| --- | --- | --- | --- |
| LINE | H5FILE | Name of the HDF5 output file | Optional. If omitted, the file is named after the input file with the `.h5` extension. At most one file name |
| LINE | `PRECISION` PREC | Precision of the per-node physics fields: `SINGLE` or `DOUBLE` | Optional. Default `DOUBLE`. See [Output Size](#output-size) |
| LINE | `EXCLUDE` NAMES | Per-node fields not to write, separated by spaces or commas | Optional. May be repeated. See [Output Size](#output-size) for the names |

Example with the default file name (input file `depletion` gives `depletion.h5`):
```
%HDF5
```

Example with a user-defined file name:
```
%HDF5
apr1400_cycle1.h5
```

Example with single precision, leaving out the reaction rate and the depletion history:
```
%HDF5
apr1400_cycle1.h5
PRECISION SINGLE
EXCLUDE nu_fission_rate
EXCLUDE history_boron_ppm, history_moderator_temperature_K, history_fuel_temperature_K
```

## Output Size

Each quantity is stored as one array over all steps, with the step as the last, fastest-varying axis. Consecutive steps are compressed together with gzip in chunks of `/metadata/steps_per_chunk` steps; because values change little from one step to the next, this compresses far better than storing each step separately. Readers such as `h5py` decompress transparently, and the values are not changed.

The number of steps per chunk is the smallest of 32, the number of steps the run will write, and the number of steps whose node fields fit in a 128 MB writer buffer (at least 1). Static calculations therefore use one step per chunk, and very large cores use fewer steps per chunk.

Two optional keywords reduce the file further:

- `PRECISION SINGLE` stores the per-node physics fields `flux`, `nu_fission_rate`, `power_density`, and the T-H node fields in single precision (about 7 significant digits). The rounding error, below 1e-7 relative, is far smaller than the solver convergence tolerance, but differences between nearly equal values, for example between steps, lose accuracy. Scalars, geometry, `burnup_MWd_kgHM`, and the history datasets always stay in double precision.
- `EXCLUDE` leaves out the named per-node fields at every step. The names are `flux`, `nu_fission_rate`, `power_density`, `fuel_temperature_K`, `moderator_temperature_K`, `coolant_density_g_cm3`, `fuel_centerline_temperature_K`, `clad_surface_temperature_K`, `burnup_MWd_kgHM`, `history_boron_ppm`, `history_moderator_temperature_K`, and `history_fuel_temperature_K`. Excluding fields does not affect the calculation or the `%CYCL` cycle file. An unknown name stops the run with an error that lists the valid names.

For the `smpl/depletion` sample (33 steps, 65104 nodes), the file is 49 MB by default and 25 MB with `PRECISION SINGLE`.

## File Layout

The file contains these top-level groups:

| Group | Content |
| --- | --- |
| `/metadata` | `schema_version` (currently 2), input file name, calculation mode, number of groups and nodes, `nx`, `ny`, `nz`, `nxx`, `nyy`, `nzz`, and the flags `has_thermal_hydraulics`, `has_transient`, and `has_depletion`. Also `normalization` and the units `flux_units`, `reaction_rate_units`, and `power_density_units`; `node_field_precision` (`double` or `single`); `steps_per_chunk`; and `excluded_node_fields`, only when `EXCLUDE` is used. With `%THER`, also the full power, plus the percent and operating power when `%DEPL` is absent. |
| `/geometry` | Node indices `ix`, `iy`, `iz`, node `material`, `node_volume_cm3`, and node widths `x_width_cm`, `y_width_cm`, `z_width_cm`. With `%THER`, also the fuel radial mesh positions |
| `/global` | Core-wide quantities, one value per step: shape `(step)`, or `(bank, step)` for control rod positions |
| `/node` | Per-node quantities: shape `(node, step)`, or `(node, group, step)` for `flux` and `nu_fission_rate` |

A state is saved once for static calculations (`FORWARD`, `ADJOINT`, `FIXEDSRC`, `BCSEARCH`), at the initial state and every time step for transients, and for `%DEPL` once for the initial state plus once per completed depletion interval (see below). Step indices start from 0. All datasets in `/global` and `/node` have the same number of steps; entries for steps at which a quantity was not computed are NaN.

| Group | Datasets |
| --- | --- |
| `/global` | `time_s` (with `%DEPL`: `time_days` instead), `reactivity` and `reactivity_pcm` (not for `FIXEDSRC` or `BCSEARCH` depletion; plus `reactivity_dollar` for transients and `keff` for `FORWARD` depletion). Depending on the problem, also `power_W`, `boron_concentration_ppm`, `control_rod_bank_position_step` and `control_rod_bank_position_cm`, and maximum and average fuel temperature, moderator temperature, and coolant density |
| `/node` | `flux`, `nu_fission_rate`, and `power_density`. With `%THER`, also `fuel_temperature_K`, `moderator_temperature_K`, `coolant_density_g_cm3`, `fuel_centerline_temperature_K`, and `clad_surface_temperature_K`. With `%DEPL`, also `burnup_MWd_kgHM`, `history_boron_ppm`, `history_moderator_temperature_K`, and `history_fuel_temperature_K`. Fields named in `EXCLUDE` are absent |

With `%DEPL`, the steps follow the rows of the depletion table in the `.out` file:

- Step 0 is the initial state before any solve. Only `time_days` (= 0) and the node burnup and history datasets have values; the other quantities are NaN at step 0.
- Step *k* (from 1) is interval *k*. Its `time_days`, burnup, and history values are at the end of the interval. Its flux, power, temperatures, boron, `keff`, and bank positions are the solution at the start of the interval, which is used to deplete over it.

Interval lengths follow from consecutive `time_days` values, and the interval power level from `power_W` divided by `/metadata/full_power_W`. If depletion stops early because the critical boron concentration falls below zero, the last step is the last completed interval.

With `%THER`, flux and power density are absolute (n/cm<sup>2</sup>/s and kW/cm<sup>3</sup>), normalized to the operating power. Without `%THER`, they are relative.

## Reading the File

Example with `h5py`:
```python
import h5py

with h5py.File('depletion.h5', 'r', rdcc_nbytes=256 * 1024**2) as f:
    time = f['global/time_days'][:]          # (step)
    power = f['node/power_density'][:, 5]    # all nodes at step 5
    history = f['node/flux'][100, 0, :]      # node 100, group 1, all steps
```

A chunk is always decompressed whole, so reading one step decompresses `steps_per_chunk` steps of that dataset. When reading step by step, open the file with a chunk cache larger than one chunk (`rdcc_nbytes` above), or read many steps at once (for example `f['node/flux'][:, :, 0:500]`). Reading the history of a node over all steps is fast.

## Schema Versions

`/metadata/schema_version` changes when the file layout changes in a way that affects readers.

| Version | Changes |
| --- | --- |
| 1 | Initial layout: one group `/steps/NNNNNN` per step with `global` and `node` subgroups. `normalization` and the units were written in every step's `global` subgroup |
| 2 | Time-major layout: `/steps/NNNNNN` replaced by `/global` and `/node`, with one dataset per quantity and the step as the last axis. Quantities not computed at a step are NaN. `normalization`, `flux_units`, `reaction_rate_units`, and `power_density_units` moved to `/metadata`. Added `node_field_precision`, `steps_per_chunk`, and `excluded_node_fields` to `/metadata`. Per-node physics fields may be single precision, and fields named in `EXCLUDE` are absent |
