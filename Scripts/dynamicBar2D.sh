#!/usr/bin/env bash
# Runs the 2D bar (targets/dynamicsBar2D.cpp, Newmark; H1 or full hybrid by "ApproximationType" of the input) for several
# meshes and polynomial orders.
#
# Usage:
#   Scripts/dynamicBar2D.sh [-p <orders>] [-i <internalOrder>] <input.json> <nx> [<nx> ...]
#     nx  elements along x (nx/4 along y): the mesh Meshes/Bar2D-nx<nx>.msh must exist
#     -p  comma-separated polynomial orders, e.g. -p 1,2,3 (default: the "pOrder" of the input)
#     -i  internal order, >= 2 for hybrid (default: the "internalOrder" of the input); u has order p + i
# Example:
#   Scripts/dynamicBar2D.sh -p 1,2,3 Inputs/Dynamic-Bar2D.json 4 8 16 32
#
# Each run goes to its own folder, Results/<input name>/p<p>i<i>/nx<N>/ (cleared first), which holds:
#   <MeshName>-p<p>i<i>-nx<N>.<step>.vtk, <MeshName>-p<p>i<i>-nx<N>.vtk.series   ParaView series (open the .series file)
#   <MeshName>-p<p>i<i>-nx<N>_Energy.txt                                        energies, balance and errors per step
#   <MeshName>-p<p>i<i>-nx<N>_Probes.txt                                        u, v, a at the probes per step
#   <MeshName>-p<p>i<i>-nx<N>_Nodes.txt                                         u_h and exact u at every node per step
#                                                                               (input "NodalOutput": true)
#   Displacement-Solution.txt, Velocity-Solution.txt, Acceleration-Solution.txt   coefficient vectors per step
#   input.json (copy of the input), run.log (screen output)
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EXE="$ROOT/build/targets/DynamicsBar2D"

usage() {
    sed -n '2,21p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    exit 1
}

ORDERS=""
INTERNAL=""
while getopts "p:i:h" opt; do
    case "$opt" in
        p) ORDERS="$OPTARG" ;;
        i) INTERNAL="$OPTARG" ;;
        *) usage ;;
    esac
done
shift $((OPTIND - 1))
[ $# -lt 2 ] && usage

INPUT="$(realpath "$1")"
shift
if [ ! -f "$INPUT" ]; then
    echo "Input file not found: $INPUT"
    exit 1
fi
if [ -z "$ORDERS" ]; then
    ORDERS="$(grep -oP '"pOrder"\s*:\s*\K[0-9]+' "$INPUT" | head -1)"
    if [ -z "$ORDERS" ]; then
        echo "No \"pOrder\" in $INPUT; give the orders with -p"
        exit 1
    fi
fi
if [ -z "$INTERNAL" ]; then
    INTERNAL="$(grep -oP '"internalOrder"\s*:\s*\K[0-9]+' "$INPUT" | head -1)"
    if [ -z "$INTERNAL" ]; then
        echo "No \"internalOrder\" in $INPUT; give it with -i"
        exit 1
    fi
fi
if ! [[ "$INTERNAL" =~ ^[0-9]+$ ]]; then
    echo "Invalid internal order: $INTERNAL"
    exit 1
fi
IFS=',' read -ra PLIST <<< "$ORDERS"
for v in "${PLIST[@]}" "$@"; do
    if ! [[ "$v" =~ ^[1-9][0-9]*$ ]]; then
        echo "Invalid order or nx: $v"
        exit 1
    fi
done
for n in "$@"; do
    if [ ! -f "$ROOT/Meshes/Bar2D-nx$n.msh" ]; then
        echo "Mesh not found: Meshes/Bar2D-nx$n.msh (generate it from Meshes/Bar2D.geo)"
        exit 1
    fi
done

echo "Building..."
if ! cmake --build "$ROOT/build" --target DynamicsBar2D -j > /dev/null; then
    echo "Build failed"
    exit 1
fi

CASE="$(basename "$INPUT" .json)"
FAILED=()
for p in "${PLIST[@]}"; do
    for n in "$@"; do
        TAG="p${p}i${INTERNAL}/nx$n"
        OUT="$ROOT/Results/$CASE/$TAG"
        rm -rf "$OUT"
        mkdir -p "$OUT"
        cp "$INPUT" "$OUT/input.json"
        echo "Running $CASE, p = $p, internal order = $INTERNAL, nx = $n -> Results/$CASE/$TAG"
        if (cd "$OUT" && "$EXE" "$INPUT" "$n" "$p" "$INTERNAL" > run.log 2>&1); then
            grep -E "^First mode|^WARNING" "$OUT/run.log" | sed 's/^/    /'
        else
            echo "    FAILED (see $OUT/run.log)"
            FAILED+=("$TAG")
        fi
    done
done

if [ ${#FAILED[@]} -gt 0 ]; then
    echo "Failed runs: ${FAILED[*]}"
    exit 1
fi
echo "Done."
