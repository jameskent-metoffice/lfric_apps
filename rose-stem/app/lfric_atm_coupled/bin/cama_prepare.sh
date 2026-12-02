#!/usr/bin/env bash
##############################################################################
# Prepares the work directory of a coupled run in which CaMa-Flood replaces the
# JULES river model. This is run from the "cama" option of the model_run app,
# before run_model.
#
#  1. Makes the CaMa-Flood driver available to the MOCI coupled drivers. An
#     existing copy is only replaced by a newer one.
#  2. Changes the river exchanges of the namcouple to those of CaMa-Flood.
#  3. Assembles a directory with the remapping weights of the coupled model and
#     those of CaMa-Flood, which MOCI links into the work directory.
#  4. Writes the files that CaMa-Flood reads next to its namelist: the
#     dimension file for runoff on its own grid, and the (single) MPI region.
##############################################################################
set -euo pipefail

: "${APPS_ROOT_DIR:?}" "${CPL_RIVER_COUNT:?}"
: "${CAMA_NX:?}" "${CAMA_NY:?}" "${CAMA_NLFP:?}"
: "${CAMA_WEST:?}" "${CAMA_EAST:?}" "${CAMA_NORTH:?}" "${CAMA_SOUTH:?}"
: "${CAMA_DATA:?}" "${CAMA_RMP_BASE:?}" "${CAMA_RMP_DIR:?}"
: "${CAMA_RMP_MERGED:?}"

script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
interface_dir=$APPS_ROOT_DIR/interfaces/cama_interface

# 1. The MOCI driver. Mirror the choice of directory made by run_model.
driver_extract_dir=${DRIVER_EXTRACT_DIR:-${CYLC_WORKFLOW_SHARE_DIR:-$CYLC_SUITE_SHARE_DIR}/fcm_make_drivers}
if [[ $driver_extract_dir == *fcm_make* ]]; then
    drivers_dir=$driver_extract_dir/extract/drivers/Coupled_Drivers
else
    drivers_dir=$driver_extract_dir/Coupled_Drivers
fi
if [[ ! -d $drivers_dir ]]; then
    echo "[FAIL] The MOCI coupled drivers were not found in $drivers_dir" >&2
    exit 1
fi
cp -u "$interface_dir/moci/Coupled_Drivers/cama_driver.py" "$drivers_dir"/

# 2. The namcouple. The number of rivers is that of NEMO.
"$script_dir/cama_namcouple.py" namcouple "$CAMA_NX" "$CAMA_NY" "$CPL_RIVER_COUNT"

# 3. The remapping weights
mkdir -p "$CAMA_RMP_MERGED"
for dir in "$CAMA_RMP_BASE" "$CAMA_RMP_DIR"; do
    if [[ ! -d $dir ]]; then
        echo "[FAIL] The remapping weights directory $dir does not exist" >&2
        exit 1
    fi
    for file in "$dir"/rmp_*; do
        ln -sf "$file" "$CAMA_RMP_MERGED/$(basename "$file")"
    done
done
weights=rmp_lfricT_to_camaT_conservative1st_dstarea_nomask.nc
if [[ ! -e $CAMA_RMP_MERGED/$weights ]]; then
    echo "[FAIL] The weights $weights are not in $CAMA_RMP_DIR" >&2
    exit 1
fi

# 4. The CaMa-Flood dimension file. The runoff is supplied on the CaMa-Flood
# grid, so there is no input matrix.
cat > cama_diminfo.txt << EOF
$CAMA_NX     !! nXX
$CAMA_NY     !! nYY
$CAMA_NLFP     !! floodplain layer
$CAMA_NX     !! input nXX
$CAMA_NY     !! input nYY
1     !! input num
NONE
$CAMA_WEST     !! west  edge
$CAMA_EAST     !! east  edge
$CAMA_NORTH     !! north edge
$CAMA_SOUTH     !! south edge
EOF

# CaMa-Flood is built with MPI, which needs the region of every grid point. It
# runs on one process, so every point is in region 1.
python3 -c "
import array, sys
array.array('i', [1] * (int(sys.argv[1]) * int(sys.argv[2]))).tofile(open('cama_mpireg.bin', 'wb'))
" "$CAMA_NX" "$CAMA_NY"

mkdir -p "$CAMA_DATA"
