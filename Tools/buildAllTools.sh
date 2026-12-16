#!/usr/bin/env bash
#
# Build every tool in Src/ (through Src/GNUmakefile) and in
# Src/ModelSpecificAnalysis, so that a tool which stops compiling is noticed.
# The AMRComplex tools have their own script, Tools/amrBuildAndTest.sh.
#
#   Tools/buildAllTools.sh [extra make arguments, e.g. COMP=llvm DEBUG=TRUE]
#
# Environment:
#   DIMS="2 3"        dimensions to build in Src/
#   JOBS=8            make -j
#   LOGDIR=...        where per-tool build logs go (default ./build_logs)
#   SKIP_MODEL=1      skip Src/ModelSpecificAnalysis
#
# decimateMEF links against qslim, which must be built first and needs the
# OpenGL headers (libgl1-mesa-dev libglu1-mesa-dev on Ubuntu):
#   (cd Src && make qslim EBASE=decimateMEF)
#
# Exits non-zero if any tool fails to build; every tool is attempted first,
# so one run reports all the failures.
#
set -u

HERE=$(cd "$(dirname "$0")" && pwd)
SRC="$HERE/../Src"
DIMS=${DIMS:-"2 3"}
JOBS=${JOBS:-8}
LOGDIR=${LOGDIR:-$(pwd)/build_logs}
SKIP_MODEL=${SKIP_MODEL:-0}
mkdir -p "$LOGDIR"

# Tools in Src/ that are deliberately not built. Keep the reason next to each.
#   combineMEF mergeMEF multMEF sliceMEF smoothMEF
#               pre-AMReX BoxLib code (winstd.H, ParmParse.H); needs a port
#   interp      a code fragment with no main()
#   convert2hdf5 needs HDF5 with the ZFP filter (set HDF5_HOME etc. to build)
SKIP="combineMEF mergeMEF multMEF sliceMEF smoothMEF interp convert2hdf5"

# Tools in Src/ that only make sense in 3D.
#   streamScatter  interpolates over surface triangles
#   decimateMEF    simplifies triangulated isosurfaces (QSlim)
ONLY_3D="streamScatter decimateMEF"

# Tools in Src/ModelSpecificAnalysis that are deliberately not built.
#   testTsolve  uses the pre-2022 PelePhysics API (mechanism.h,
#               chemistry_file.H); needs a port
SKIP_MODEL_TOOLS="testTsolve"

# Sources in Src/ that are libraries or belong to GNUmakefile.AMRComplex.
is_library () {
    case $1 in
        AMR*|amr*|makeTestPlt|StreamData|StreamPC|AMReX_buildInfo) return 0 ;;
    esac
    return 1
}

FAILED=""
build () {  # build <dir> <tool> <label> [make args...]
    local dir=$1 tool=$2 label=$3; shift 3
    local log="$LOGDIR/$label.log"
    printf "  %-40s " "$label"
    if (cd "$dir" && make -j "$JOBS" EBASE="$tool" "$@" > "$log" 2>&1); then
        echo "ok"
    else
        echo "FAILED (see $log)"
        FAILED="$FAILED $label"
    fi
}

for D in $DIMS; do
    echo "Src/ in ${D}D"
    for f in "$SRC"/*.cpp; do
        t=$(basename "$f" .cpp)
        is_library "$t" && continue
        [[ " $SKIP " == *" $t "* ]] && continue
        [ "$D" != 3 ] && [[ " $ONLY_3D " == *" $t "* ]] && continue
        build "$SRC" "$t" "${t}.${D}d" DIM="$D" "$@"
    done
done

if [ "$SKIP_MODEL" != "1" ]; then
    echo "Src/ModelSpecificAnalysis in 3D"
    MS="$SRC/ModelSpecificAnalysis"
    if (cd "$MS" && make TPL "$@" > "$LOGDIR/ModelSpecific_TPL.log" 2>&1); then
        for f in "$MS"/*.cpp; do
            t=$(basename "$f" .cpp)
            [ "$t" = AMReX_buildInfo ] && continue
            [[ " $SKIP_MODEL_TOOLS " == *" $t "* ]] && continue
            build "$MS" "$t" "ModelSpecific_${t}" "$@"
        done
    else
        echo "  TPL (sundials) build FAILED (see $LOGDIR/ModelSpecific_TPL.log)"
        FAILED="$FAILED ModelSpecific_TPL"
    fi
fi

echo
if [ -n "$FAILED" ]; then
    echo "Failed:$FAILED"
    exit 1
fi
echo "All tools built."
