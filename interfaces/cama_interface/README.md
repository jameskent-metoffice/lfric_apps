# CaMa-Flood interface

Couples the [CaMa-Flood](https://github.com/global-hydrodynamics/CaMa-Flood_v4)
river routing model to the LFRic coupled model, in place of the JULES river
model (`river.exe`). CaMa-Flood runs as an OASIS3-MCT component next to LFRic and
NEMO. It is built from the `feature/oasis_mct` branch of the fork
`fitsumwoldemeskel/CaMa-Flood_v4`, in which CaMa-Flood receives runoff through
OASIS3-MCT (`src/OASIS`). The commit is pinned in `dependencies.yaml`.

## How it works

```
LFRic ──surf_roff, sub_surf_roff──▶ CaMa-Flood ──outflow_per_river──▶ NEMO
        [kg m-2 s-1, CaMa grid]                   [kg s-1, one per river]
```

The exchanges, field names, grids and coupling period are those of `river.exe`,
so LFRic (`interfaces/coupled_interface`) and NEMO do not change. Only the river
section of the namcouple does, and the weights from LFRic to the river grid.

* LFRic sends its runoff, remapped by OASIS onto the CaMa-Flood map grid
  (`camaT`, 1440 x 720 for the global 15 minute map). CaMa-Flood reads it on that
  grid with no input matrix of its own (`LINTERP=.FALSE.`), in units of mm s-1
  (`DROFUNIT=1000`).
* The branch only receives runoff. The sending of the river discharge is added
  here (`source/cama_send_mod.F90`): the discharge of every river mouth that
  drains to the ocean (river and floodplain outflow) is added to the NEMO river
  number found there in a map of river numbers on the CaMa-Flood grid, and
  converted to kg s-1 (1000 kg m-3).
* At each coupling time the discharge is sent first and the runoff is then
  received, and CaMa-Flood advances by the coupling period (3600 s). This is the
  order of `river.exe`, and the `SEQ` values of the namcouple depend on it.
* Inland basins (CaMa-Flood `nextx = -10`) are not sent to the ocean, as with the
  JULES river model; the water that leaves them is lost. The coupled C48
  namcouple does not exchange the inland basin flow with LFRic.
* CaMa-Flood runs on a single rank: the OASIS partition of the discharge is
  serial.

## Contents

| Path | Purpose |
| ---- | ------- |
| `source/cama_send_mod.F90` | Sends the discharge of the rivers to the ocean |
| `source/MAIN_cmf_cama.F90` | Program: sends, receives runoff, advances CaMa-Flood |
| `build/build_cama.sh` | Builds `cama.exe` from the CaMa-Flood source and the above |
| `moci/Coupled_Drivers/cama_driver.py` | The MOCI driver for the `cama` component |
| `tools/make_cama_ancils.py` | River number map, `CDIMINFO` file and SCRIP grid |
| `tools/make_cama_test_ancils.py` | Test map and weights, when the real ones are not available |

In `rose-stem/`:

| Path | Purpose |
| ---- | ------- |
| `app/build_cama/` | Builds CaMa-Flood (runs `build_cama.sh`) |
| `app/lfric_atm_coupled/opt/rose-app-cama.conf` | The `cama` option of the coupled app: CaMa-Flood namelists, `models`, command |
| `app/lfric_atm_coupled/bin/cama_prepare.sh` | Prepares the work directory before `run_model` |
| `app/lfric_atm_coupled/bin/cama_namcouple.py` | Changes the river exchanges of the namcouple |
| `templates/` | The `cama` task setting, its defaults, environment and build task |

## Running the test

The test `nwp_gc6_cama-C48_MG` is the same as `nwp_gc6-C48_MG` (C48 and ORCA025)
except that its task definition sets `"cama": true` and adds the `cama` option to
`opt_confs`. Run it with the group `lfric_atm_coupled_cama_ex1a`:

```
rose stem --group=lfric_atm_coupled_cama_ex1a
cylc play <workflow name>
```

CaMa-Flood is only extracted (a clone of the fork) when a requested task sets
`"cama"`. Do not use `USE_HEADS` with it: that takes the default branch of the
fork, which has no OASIS coupling. Tasks without `"cama": true` are unchanged and
build and run `river.exe`.

The test has no known good output yet: after the first successful run set
`kgo_checks` to `["checksum"]` and add the checksum.

## Data that is needed

All of the following are in one directory, `cama_ancil_dir` in the task definition
(for the test: `/data/users/james.kent/lfric_data/camaflood_data/ancils/cama_rose`
on EXAB). The paths can be set separately with `cama_map_dir`,
`cama_river_number_file` and `cama_rmp_dir`, and a start file with `cama_start`.
The test data is on EXAB only, so the run must be on EXAB.

1. **CaMa-Flood river map**, `glb_15min/`, for the global 15 minute map:
   `nextxy.bin`, `ctmare.bin`, `elevtn.bin`, `nxtdst.bin`, `rivlen.bin`,
   `fldhgt.bin` (10 layers), `rivwth_gwdlr.bin`, `rivhgt.bin`, `rivman.bin` and
   `bifprm.txt`. The real map is part of the CaMa-Flood distribution, which
   requires registration and has its own licence terms. The grid is given by
   `cama_nx`, `cama_ny`, `cama_west` etc.
2. **River number map**, `glb_15min_river_number.bin`, the NEMO river number of
   each river mouth on the CaMa-Flood grid:
   ```
   make_cama_ancils.py river-numbers --map-dir <map> --river-number-file \
       <river_number_trip.nc> --output glb_15min_river_number.bin
   ```
   `river_number_trip.nc` is the JULES river number ancillary that NEMO's river
   numbers come from (1681 rivers for C48 and ORCA025, `CPL_RIVER_COUNT` in the
   app). Check the report for mouths that are not mapped, which are not sent to
   the ocean. The number of rivers is the size of the field in the namcouple, so
   it must be that of NEMO.
3. **Remapping weights** from LFRic to the CaMa-Flood grid,
   `remapping_weights/rmp_lfricT_to_camaT_conservative1st_dstarea_nomask.nc`.
   `make_cama_ancils.py scrip-grid` writes a description of the CaMa-Flood grid for
   the tool that made the LFRic to river weights (`generate_weights`). The rows of
   the grid run from north to south and the destination index is
   `x + (y - 1) * nx`. `cama_prepare.sh` links these with the weights of the
   coupled model (`cama_rmp_base`), so this directory only needs the new file.
4. **A restart file** (optional), `cama_start`. Without one CaMa-Flood starts
   from zero storage (which is not empty: CaMa-Flood starts with some water in
   its rivers). Segments of a continuation run restart from the latest
   `restart*.bin` of the previous segment.

### Test data

`tools/make_cama_test_ancils.py` makes the three sets above when the real map and
the ESMF weights are not available (not for science):

```
make_cama_test_ancils.py map --trip-file qrparm.rivseq.nc --output-dir glb_15min
make_cama_ancils.py river-numbers --map-dir glb_15min \
    --river-number-file river_number_trip.nc --output glb_15min_river_number.bin
make_cama_test_ancils.py weights \
    --source-weights-file rmp_lfricT_to_rivT_conservative1st_dstarea_nomask.nc \
    --output remapping_weights/rmp_lfricT_to_camaT_conservative1st_dstarea_nomask.nc
```

* The map is made from the TRIP river directions of the coupled model (so its
  river mouths are those of the JULES river model and match NEMO's rivers). Width,
  depth, slope and the floodplain profile are made up, from relations fitted to
  the Mekong sample map of CaMa-Flood.
* The weights are approximate, first order, destination area normalised
  conservative weights, from the LFRic cells of an existing weights file.
  `check-weights` compares them with ESMF weights of the same grids.
* The input files for C48 and ORCA025 are in
  `$BIG_DATA_DIR/ancils/basic-gc/Ticket147/C48/n96e/orca025/remapping_weights`.

## Building

`build_cama.sh` compiles CaMa-Flood (double precision, with MPI, without netCDF:
all files are plain binary) and links it with OASIS3-MCT. The OASIS include and
library directories are taken from `FFLAGS` and `LDFLAGS`, where the OASIS module
of the coupled model puts them, or from `OASIS_ROOT` or `prism_path`. Only the
OASIS directories are taken: the other directories in those variables are NetCDF
and HDF5 builds that are not those of the Cray compiler wrapper, and mixing the
two makes OASIS crash when it writes its grid files. See the header of the script
for the other options (`FC`, `CAMA_COMPILER`: CCE, GNU and Intel are supported).
CaMa-Flood runs on a single rank (`ROSE_LAUNCHER_PREOPTS_CAMA = -n 1 -ppn 1`).

## The MOCI driver

The coupled model is launched by the MOCI `Coupled_Drivers`, which need a driver
for every entry of `models`. MOCI at the pinned version has `rivers_driver.py`
but none for CaMa-Flood, so `moci/Coupled_Drivers/cama_driver.py` is copied next
to the MOCI drivers by `cama_prepare.sh` (an existing copy is only replaced by a
newer one). If MOCI gets a CaMa-Flood driver, that is where it belongs and this
file can be removed.

The MCT driver of MOCI does not know the `cama` component, so `cama` is not in
`COUPLING_COMPONENTS` (it only uses that to clean up debug files). The namcouple
is what couples it, and `cama_namcouple.py` edits it at the start of the run:

* the runoff goes to the grid `camaT` (`CAMA_NX` x `CAMA_NY`) with the weights
  `rmp_lfricT_to_camaT_...`;
* the river outflow to the ocean has `CPL_RIVER_COUNT` points;
* the inland basin flow of the JULES river model is removed if it is present;
* the number of fields is updated.

The driver sets the run dates and the restart file in the CaMa-Flood namelist.
CaMa-Flood uses the Gregorian calendar, so with the 360 day calendar of the
coupled tests it can only run within one month of 28 days or less. It can only
start and end on the hour.

## Things to know

* LFRic receives nothing from the river model in the coupled C48 namcouple (the
  inland basin flow is not exchanged), so LFRic results do not depend on whether
  the river model is JULES or CaMa-Flood. NEMO's river runoff does.
* CaMa-Flood writes its output (`CAMAhist` in the history directory) daily and
  overwrites it when the next segment runs. Only the restarts are kept.
* `kgo_checks` are empty until the first run has produced a checksum.
