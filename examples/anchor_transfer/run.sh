#!/bin/bash
# One replica of the anchor-transfer runs: melt, liquid, quench (README.md in this directory).
#   bash run.sh SYSTEM OUT SEED
#     SYSTEM  p1 | s7 | c8 | s14
#     OUT     replica directory; the stages go to OUT/melt, OUT/liquid, OUT/quench
#     SEED    replica seed S: the melt uses S, the liquid S + 1, the quench S + 3 (p1) or S + 2 (s7, c8, s14)
# Environment: MNEMO (the binary, default mnemo), THREADS (default 1), SCALE (multiplies every stage length;
# default 1, a small value such as 0.001 gives a quick test of the whole chain).
set -euo pipefail

if [ $# -ne 3 ]; then
    sed -n '2,9p' "$0" >&2
    exit 2
fi
SYSTEM=$1
SEED=$3
mkdir -p "$2"
OUT=$(cd "$2" && pwd)
MNEMO=${MNEMO:-mnemo}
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

case "$SYSTEM" in
p1)  SYS=();                                                               MELT=500;  QUENCH=20000 ;;
s7)  SYS=(-chains 128 -beads-per-chain 32 -motifs-per-chain 4);            MELT=2000; QUENCH=50000 ;;
c8)  SYS=(-chains 64 -beads-per-chain 64 -motifs-per-chain 8);             MELT=2000; QUENCH=50000 ;;
s14) SYS=(-chains 64 -beads-per-chain 64 -motifs-per-chain 4);             MELT=2000; QUENCH=50000 ;;
*)   echo "run.sh: SYSTEM must be p1, s7, c8 or s14" >&2; exit 2 ;;
esac

# stage NAME TAU SEED OPTIONS...
stage() {
    local name=$1 tau=$2 seed=$3
    shift 3
    "$MNEMO" -run "$@" -seed "$seed" -steps "$(steps_of "$tau")" -threads "$THREADS" -out "$OUT/$name"
}

if [ "$SYSTEM" = p1 ]; then
    n=$(steps_of 500)
    stage melt 500 "$SEED" -a system.in -stickers off \
        -traj-every "$(every 50 "$n")" -thermo-every "$(every 10 "$n")" -checkpoint-every "$(every 100 "$n")"
    stage liquid 500 $((SEED + 1)) -a system.in -stickers on -switch-rate 0 -from "$OUT/melt/checkpoint.mnm" \
        -traj-every "$(every 50 "$n")" -thermo-every "$(every 10 "$n")" -checkpoint-every "$(every 100 "$n")"
    n=$(steps_of "$QUENCH")
    stage quench "$QUENCH" $((SEED + 3)) -a quench.in -dg0 0 -from "$OUT/liquid/checkpoint.mnm" \
        -traj-every "$(every 10 "$n")" -thermo-every "$(every 10 "$n")" -stress-every 10 \
        -checkpoint-every "$(every 100 "$n")"
else
    n=$(steps_of "$MELT")
    stage melt "$MELT" "$SEED" -a system.in "${SYS[@]}" -stickers off \
        -traj-every "$(every 100 "$n")" -thermo-every "$(every 10 "$n")" -checkpoint-every "$(every 100 "$n")"
    n=$(steps_of 500)
    stage liquid 500 $((SEED + 1)) -a system.in "${SYS[@]}" -stickers on -switch-rate 0 -dg0 2 \
        -from "$OUT/melt/checkpoint.mnm" \
        -traj-every "$(every 100 "$n")" -thermo-every "$(every 10 "$n")" -checkpoint-every "$(every 100 "$n")"
    n=$(steps_of "$QUENCH")
    stage quench "$QUENCH" $((SEED + 2)) -a quench.in "${SYS[@]}" -dg0 0 -from "$OUT/liquid/checkpoint.mnm" \
        -traj-every "$(every 10 "$n")" -thermo-every "$(every 10 "$n")" -checkpoint-every "$(every 100 "$n")"
fi
