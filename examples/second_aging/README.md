# Second-aging runs

One dense slab of the second-aging study, from the melt to every kind of second aging: the slab ages, a pulse with a
free-energy cost x of the ordered state (`-dg0`) dissolves the order, and the slab ages again at x = 0, untouched, with
all bonds removed, or with chosen pairs of motifs barred from bonding.

| File | Content |
|---|---|
| `system.in` | system, force field and dynamics shared by every stage |
| `run.sh` | the stages, each a separate run from the last checkpoint of an earlier one |
| `change_bonds.py` | removes bonds from a checkpoint and writes the pairs for `-forbid-links` and `-only-links` (numpy, scipy) |

    MNEMO=/path/to/mnemo THREADS=8 bash run.sh runs/k00 1000
    SCALE=0.002 bash run.sh smoke 1          # the whole chain on 0.2 % of the lengths

| Stage | Length (tau0) | What it does |
|---|---|---|
| `melt`, `loose_liquid`, `dense_liquid` | 1500, 2500, 2000 | a dense liquid that cannot order |
| `age` | 400 | first aging, x = 0 |
| `fast_pulse`, `slow_pulse` | 40 at x = 5, 346 at x = 4 | dissolve the order; both leave about 2 % |
| `again_fast`, `again_slow` | 30 | second aging of the untouched slab |
| `no_bonds`, `again_no_bonds` | 5, 30 | every bond and every ordered state removed, none can form for 5 tau0; then the second aging |
| `again_former_barred` | 30 | the pairs that were bonded in a strand before the pulse may not bond again |
| `again_other_barred` | 30 | as many pairs of the same motifs with other neighbours may not bond |
| `again_former_only` | 30 | a motif that was ordered before the pulse may bond only with its former partners |

At full length the chain takes days on one core; the later stages can be run side by side. The loose slab of the study
has `-attraction 0.65` throughout, no `dense_liquid` stage, a first aging of 100 tau0 and a pulse of 5 tau0 at x = 5.
In some groups one layer was slowed in the first aging only, for the core of the loose slab with

    -zone-gamma 5.86883 -zone-side core -zone-depth 4 -zone-half H

with H the half-thickness of the slab. The droplets have 1024 chains in a cubic box: `-chains 1024 -density 0.1
-box-ratio 1 -start drop`.
