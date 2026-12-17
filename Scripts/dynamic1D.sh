#!/usr/bin/env bash
# Runs the 1D bar (targets/dynamics1D.cpp, H1 + Newmark) for several meshes and polynomial orders.
#
# Usage:
#   Scripts/dynamic1D.sh [-p <orders>] <input.json> <nElements> [<nElements> ...]
#     -p  comma-separated polynomial orders, e.g. -p 1,2,3 (default: the "pOrder" of the input)
# Example:
#   Scripts/dynamic1D.sh -p 1,2,3 Inputs/Dynamic-LongBar.json 4 8 16 32
#
# Each run goes to its own folder, Results/<input name>/p<p>/nel<N>/ (cleared first), which holds:
#   <MeshName>-p<p>-nel<N>.<step>.vtk, <MeshName>-p<p>-nel<N>.vtk.series   ParaView series (open the .series file)
#   <MeshName>-p<p>-nel<N>_Energy.txt                                      energies, balance and errors per step
#   <MeshName>-p<p>-nel<N>_Probes.txt                                      u, v, a at the probes per step
#   <MeshName>-p<p>-nel<N>_Nodes.txt                                       u_h and exact u at every node per step
#                                                                          (input "NodalOutput": true)
#   Displacement-Solution.txt, Velocity-Solution.txt, Acceleration-Solution.txt   coefficient vectors per step
#   input.json (copy of the input), run.log (screen output)
set -uo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
EXE="$ROOT/build/targets/Dynamics1D"

usage() {
    sed -n '2,17p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'
    exit 1
}

ORDERS=""
while getopts "p:h" opt; do
    case "$opt" in
        p) ORDERS="$OPTARG" ;;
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
IFS=',' read -ra PLIST <<< "$ORDERS"
for v in "${PLIST[@]}" "$@"; do
    if ! [[ "$v" =~ ^[1-9][0-9]*$ ]]; then
        echo "Invalid order or number of elements: $v"
        exit 1
    fi
done

echo "Building..."
if ! cmake --build "$ROOT/build" --target Dynamics1D -j > /dev/null; then
    echo "Build failed"
    exit 1
fi

CASE="$(basename "$INPUT" .json)"
FAILED=()
for p in "${PLIST[@]}"; do
    for n in "$@"; do
        OUT="$ROOT/Results/$CASE/p$p/nel$n"
        rm -rf "$OUT"
        mkdir -p "$OUT"
        cp "$INPUT" "$OUT/input.json"
        echo "Running $CASE, p = $p, $n elements -> Results/$CASE/p$p/nel$n"
        if (cd "$OUT" && "$EXE" "$INPUT" "$n" "$p" > run.log 2>&1); then
            grep -E "^First mode|^WARNING" "$OUT/run.log" | sed 's/^/    /'
        else
            echo "    FAILED (see $OUT/run.log)"
            FAILED+=("p$p/nel$n")
        fi
    done
done

if [ ${#FAILED[@]} -gt 0 ]; then
    echo "Failed runs: ${FAILED[*]}"
    exit 1
fi
echo "Done."
