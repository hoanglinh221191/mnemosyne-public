#!/bin/bash
# One dense slab of the second-aging study: prepare, age, dissolve the order, age again (README.md in this directory).
#   bash run.sh OUT SEED
# Environment: MNEMO (the binary, default mnemo), PYTHON (default python3, with numpy and scipy), THREADS (default 1),
# SCALE (multiplies every stage length; default 1, a small value such as 0.002 gives a quick run of the whole chain).
set -euo pipefail

if [ $# -ne 2 ]; then
    sed -n '2,5p' "$0" >&2
    exit 2
fi
mkdir -p "$1"
OUT=$(cd "$1" && pwd)
SEED=$2
MNEMO=${MNEMO:-mnemo}
PYTHON=${PYTHON:-python3}
THREADS=${THREADS:-1}
SCALE=${SCALE:-1}
cd "$(dirname "$0")"

# Steps of T tau0 at dt = 0.005, scaled; at least one step.
steps_of() {
    awk -v t="$1" -v s="$SCALE" 'BEGIN { n = int(t * s / 0.005 + 0.5); if (n < 1) n = 1; printf "%d", n }'
}
# Output intervals stay at their production values unless SCALE shortens the stage below them.
every() {
    awk -v t="$1" -v n="$2" 'BEGIN { e = int(t / 0.005 + 0.5); if (e > n) e = n; printf "%d", e }'
}
# stage NAME AFTER TAU FRAME OPTIONS...: a run of TAU tau0 from the checkpoint of AFTER (- for a new system)
n=0
stage() {
    local name=$1 after=$2 steps frame from=()
    steps=$(steps_of "$3")
    frame=$(every "$4" "$steps")
    shift 4
    [ "$after" = - ] || from=(-from "$OUT/$after/checkpoint.mnm")
    n=$((n + 1))
    echo "$name: $steps steps"
    "$MNEMO" -run -a system.in "${from[@]}" -steps "$steps" -seed $((SEED + n)) -threads "$THREADS" \
        -traj-every "$frame" "$@" -out "$OUT/$name"
}
# bonds KIND: the end of the fast pulse with some bonds removed, in $OUT/start_KIND
bonds() {
    mkdir -p "$OUT/start_$1"
    "$PYTHON" -B change_bonds.py "$1" "$OUT/age/checkpoint.mnm" "$OUT/fast_pulse/checkpoint.mnm" \
        "$OUT/start_$1/checkpoint.mnm" "$OUT/start_$1/pairs.mnm"
}

# A dense liquid that cannot order (every motif D, no switches).
stage melt - 1500 10 -stickers off -attraction 0.65 -thermostat langevin
stage loose_liquid melt 2500 10 -attraction 0.65 -switch-rate 0 -bond-rate 1 -dg0 2
stage dense_liquid loose_liquid 2000 10 -switch-rate 0 -bond-rate 1 -dg0 2

# First aging, then two pulses that leave about the same order.
stage age dense_liquid 400 10
stage fast_pulse age 40 5 -dg0 5
stage slow_pulse age 346 10 -dg0 4

# Second aging, untouched.
stage again_fast fast_pulse 30 2
stage again_slow slow_pulse 30 2

# No bond and no order for 5 tau0, then the second aging.
bonds all
stage no_bonds start_all 5 1 -dg0 5 -switch-rate 0 -new-links off
stage again_no_bonds no_bonds 30 2

# Former pairs barred, as many other pairs barred, former pairs only.
bonds former
stage again_former_barred start_former 30 2 -forbid-links "$OUT/start_former/pairs.mnm"
bonds other
stage again_other_barred start_other 30 2 -forbid-links "$OUT/start_other/pairs.mnm"
bonds only
stage again_former_only start_only 30 2 -only-links "$OUT/start_only/pairs.mnm"
