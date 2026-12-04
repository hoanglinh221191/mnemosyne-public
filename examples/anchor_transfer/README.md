# Anchor-transfer runs

The inputs and the stage protocol of the production runs of the anchor-transfer study: chains of 4096 beads in all at
density 0.70, quenched from a liquid of disordered motifs into the model with D <-> O switching, after which the
sticker network ages.

| File | Content |
|---|---|
| `system.in` | system, force field and dynamics shared by every stage |
| `quench.in` | the quench: `system.in` with switching on and four O-O parameters changed |
| `run.sh` | one replica: melt, liquid, quench |

Systems (sticker = the third bead of each 4-bead motif; spacers split evenly):

| System | Chains x beads | Motifs per chain | Sticker spacing (beads) | Melt (tau0) | Quench (tau0) |
|---|---|---|---|---|---|
| `p1`  | 128 x 32 | 4 | 7     | 500  | 20000 |
| `s7`  | 128 x 32 | 4 | 7     | 2000 | 50000 |
| `c8`  | 64 x 64  | 8 | 7-8   | 2000 | 50000 |
| `s14` | 64 x 64  | 4 | 13-14 | 2000 | 50000 |

Stages, each a separate run (`-from` the previous stage's last checkpoint):
1. **melt**: stickers off, from the lattice start, seed S;
2. **liquid**: 500 tau0 with stickers on, every motif D, no switching (dg0 = 2), seed S + 1;
3. **quench**: `quench.in` at dg0 = 0, a frame and a thermo row every 10 tau0, seed S + 3 (`p1`) or S + 2.

The `p1` quench also writes a pressure-tensor row every 10 steps. In the study, each `p1` replica had a second
quench: the liquid continued for 3500 tau0 more (seed S + 2) and was quenched from there (seed S + 4). The `s7`, `c8`
and `s14` replicas used S = 20000000 + 1000 r + 100 i for replica r and i = 0, 1, 2.

    MNEMO=/path/to/mnemo THREADS=8 bash run.sh c8 runs/c8/r00 20000100
    SCALE=0.001 bash run.sh p1 smoke/p1 1          # the whole chain on 0.1 % of the lengths

The second-link rows of the study come from the quench directories, with the default windows (ages 1000, 10000 and
19000 tau0 from the first frame, half width 500 tau0, horizon 2 tau0, w = 0.75 and 1.3). A list file names the runs,
relative to its own directory:

    (cd runs/c8 && ls -d r*/quench > quench_runs.txt)
    mnemo -risk-rows runs/c8/quench_runs.txt -risk-npy on -risk-d2 on -threads 8 -out rows/c8

A stage that was interrupted goes on bit for bit with the same command plus `-continue` (`-max-hours` stops a run
cleanly before a job's time limit).
