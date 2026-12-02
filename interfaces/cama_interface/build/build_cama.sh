#!/usr/bin/env bash
##############################################################################
# Builds CaMa-Flood as an OASIS3-MCT component (cama.exe), to be used in place
# of the JULES river model (river.exe).
#
# CaMa-Flood is built from the OASIS coupling that is part of its source
# (src/OASIS: runoff is received through OASIS3-MCT) with the sending of the
# river discharge to the ocean and the main program of
# interfaces/cama_interface/source. CaMa-Flood is not an FCM project, so the
# modules are compiled here in the order of the OBJECTS list of its OASIS
# Makefile.
#
# Environment variables:
#   CAMA_SOURCE      Root of the CaMa-Flood source (required)
#   CAMA_MAKE_DIR    Install location, where build/bin/cama.exe is written
#                    (default: $CYLC_WORKFLOW_SHARE_DIR/$CYLC_TASK_NAME)
#   CAMA_OVERLAY_DIR Directory of cama_send_mod.F90 and MAIN_cmf_cama.F90
#                    (default: ../source of this script)
#   FC               Fortran MPI compiler (default: ftn)
#   CAMA_COMPILER    cce, gnu or intel; the flags to use for FC
#                    (default: cce when FC=ftn, otherwise gnu)
#   CAMA_OMP         true to build with OpenMP (default: false)
#   CAMA_FFLAGS_EXTRA Further compiler flags
#   OASIS_ROOT       Root of the OASIS3-MCT installation (default: $prism_path)
#   OASIS_INC        Directories holding mod_oasis.mod (default: the -I flags of
#                    FFLAGS when the OASIS module put them there, else from OASIS_ROOT)
#   OASIS_LIBS       Link flags for OASIS3-MCT (default: the -L flags of LDFLAGS
#                    in that case, else from OASIS_ROOT)
#   OASIS_EXTRA_LIBS Further link flags, e.g. netCDF if FC is not a wrapper
#
# CaMa-Flood is built in double precision with MPI and without netCDF: the
# coupled configuration reads and writes plain binary files only.
##############################################################################
set -euo pipefail

: "${CAMA_SOURCE:?CAMA_SOURCE must point at the CaMa-Flood source}"
FC=${FC:-ftn}
if [[ -z ${CAMA_COMPILER:-} ]]; then
    if [[ $FC == ftn ]]; then CAMA_COMPILER=cce; else CAMA_COMPILER=gnu; fi
fi
CAMA_OMP=${CAMA_OMP:-false}
CAMA_MAKE_DIR=${CAMA_MAKE_DIR:-${CYLC_WORKFLOW_SHARE_DIR:-.}/${CYLC_TASK_NAME:-build_cama}}
script_dir=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
overlay_dir=$(cd "${CAMA_OVERLAY_DIR:-$script_dir/../source}" && pwd)

OASIS_ROOT=${OASIS_ROOT:-${prism_path:-}}
# The OASIS3-MCT module of the coupled model puts its include and library
# directories in FFLAGS and LDFLAGS, which the compiler does not read itself.
# Only the OASIS ones are taken: the other directories there are those of
# NetCDF and HDF5 builds that are not the ones of the compiler wrapper, which
# links the NetCDF of the loaded Cray modules as NEMO does. Mixing the two
# makes OASIS crash when it writes its grid files.
oasis_flags_inc=""
oasis_flags_lib=""
if [[ ${FFLAGS:-} == *psmile* ]]; then
    for word in $FFLAGS; do
        if [[ $word == -I*oasis* || $word == -I*psmile* ]]; then oasis_flags_inc+=" $word"; fi
    done
    for word in ${LDFLAGS:-}; do
        if [[ $word == -L*oasis* ]]; then oasis_flags_lib+=" $word"; fi
    done
fi
if [[ -z ${OASIS_INC+x} ]]; then
    if [[ -n $oasis_flags_inc ]]; then
        OASIS_INC=""
    else
        : "${OASIS_ROOT:?Set OASIS_ROOT (or prism_path), or OASIS_INC and OASIS_LIBS}"
        OASIS_INC="$OASIS_ROOT/build/lib/mct $OASIS_ROOT/build/lib/psmile.MPI1 $OASIS_ROOT/build/lib/scrip"
    fi
fi
if [[ -z ${OASIS_LIBS+x} ]]; then
    if [[ -n $oasis_flags_lib ]]; then
        OASIS_LIBS="$oasis_flags_lib -lpsmile.MPI1 -lscrip -lmct -lmpeu"
    else
        : "${OASIS_ROOT:?Set OASIS_ROOT (or prism_path), or OASIS_INC and OASIS_LIBS}"
        OASIS_LIBS="-L$OASIS_ROOT/lib -lpsmile.MPI1 -lscrip -lmct -lmpeu"
    fi
fi
OASIS_EXTRA_LIBS=${OASIS_EXTRA_LIBS:-}

build_dir="$CAMA_MAKE_DIR/build"
obj_dir="$build_dir/obj"
src_dir="$build_dir/src"
bin_dir="$build_dir/bin"

# Compiler specific flags: preprocessing, line length, module directory and OpenMP
case $CAMA_COMPILER in
    cce)
        flags="-DUseMPI_CMF -O2 -N 255 -J $obj_dir"
        if [[ $CAMA_OMP == true ]]; then flags+=" -h omp"; else flags+=" -h noomp"; fi
        ;;
    gnu)
        flags="-DUseMPI_CMF -O2 -cpp -ffree-line-length-none -J$obj_dir"
        if [[ $CAMA_OMP == true ]]; then flags+=" -fopenmp"; fi
        ;;
    intel)
        flags="-DUseMPI_CMF -O2 -fpp -extend-source 400 -module $obj_dir"
        if [[ $CAMA_OMP == true ]]; then flags+=" -qopenmp"; else flags+=" -qno-openmp"; fi
        ;;
    *)
        echo "[FAIL] Unknown CAMA_COMPILER '$CAMA_COMPILER'" >&2
        exit 1
        ;;
esac
flags+=" ${CAMA_FFLAGS_EXTRA:-}"

makefile=$CAMA_SOURCE/src/OASIS/Makefile
if [[ ! -f $makefile ]]; then
    echo "[FAIL] $CAMA_SOURCE does not contain the CaMa-Flood OASIS coupling (src/OASIS)" >&2
    exit 1
fi
for file in cama_send_mod.F90 MAIN_cmf_cama.F90; do
    if [[ ! -f $overlay_dir/$file ]]; then
        echo "[FAIL] $overlay_dir/$file not found" >&2
        exit 1
    fi
done

# The modules, in dependency order, from the OBJECTS list of the Makefile. The
# sending of the discharge uses the OASIS coupling, so it comes after it.
modules=""
for object in $(awk '/^OBJECTS=/{found=1; next} found {more = ($0 ~ /\\[ \t]*$/); gsub(/\\/, ""); print; if (!more) exit}' "$makefile"); do
    module=${object%.o}
    modules+=" $module"
    if [[ $module == cmf_ctrl_oasis_mod ]]; then modules+=" cama_send_mod"; fi
done
if [[ $modules != *" cmf_ctrl_oasis_mod cama_send_mod"* ]]; then
    echo "[FAIL] Could not find cmf_ctrl_oasis_mod in the OBJECTS of $makefile" >&2
    exit 1
fi

rm -rf "$build_dir"
mkdir -p "$obj_dir" "$bin_dir" "$src_dir"

# Compile from a private copy: compilers search the directory of a source file
# for module files, so stale build products in the shared source tree must not
# be picked up. Sources of src/OASIS replace those of src of the same name.
cp "$CAMA_SOURCE"/src/*.F90 "$src_dir"
cp "$CAMA_SOURCE"/src/OASIS/*.F90 "$src_dir"
cp "$overlay_dir"/cama_send_mod.F90 "$overlay_dir"/MAIN_cmf_cama.F90 "$src_dir"
rm -f "$src_dir"/MAIN_cmf.F90 "$src_dir"/MAIN_cmf_oasis.F90

oasis_inc_flags=$oasis_flags_inc
for dir in $OASIS_INC; do oasis_inc_flags+=" -I$dir"; done
echo "[INFO] OASIS include flags:$oasis_inc_flags"
echo "[INFO] OASIS link flags: $OASIS_LIBS $OASIS_EXTRA_LIBS"

objects=""
# The flags are lists of words, so they must not be quoted
# shellcheck disable=SC2086
for module in $modules MAIN_cmf_cama; do
    if [[ ! -f $src_dir/$module.F90 ]]; then
        echo "[FAIL] No source for module $module" >&2
        exit 1
    fi
    echo "[INFO] Compiling $module"
    $FC $flags -I"$obj_dir" $oasis_inc_flags -c "$src_dir/$module.F90" -o "$obj_dir/$module.o"
    objects+=" $obj_dir/$module.o"
done

echo "[INFO] Linking cama.exe"
ldflags=""
case $CAMA_COMPILER in
    cce)   if [[ $CAMA_OMP == true ]]; then ldflags="-h omp"; else ldflags="-h noomp"; fi ;;
    gnu)   if [[ $CAMA_OMP == true ]]; then ldflags="-fopenmp"; fi ;;
    intel) if [[ $CAMA_OMP == true ]]; then ldflags="-qopenmp"; fi ;;
esac
# shellcheck disable=SC2086
$FC $ldflags -o "$bin_dir/cama.exe" $objects $OASIS_LIBS $OASIS_EXTRA_LIBS

echo "[INFO] Built $bin_dir/cama.exe"
