# Analysis

    mnemo -analyze <run dir> -out <dir> [-ages first:last:stride] [-msd-origins N] [-order-radius X]
          [-frames first:last:stride] [-profile-bin X] [-dense-window X] [-dilute-window X]
          [-stress-skip X] [-stress-lag X] [-order-contact X] [-order-angle X] [-order-shuffles N]
          [-order-object aligned|component] [-order-size N -order-q X -order-persist X] [-order-quench X]
    mnemo -order-survival <dir | list> -out <dir> -order-size N [-order-object aligned|component] [-order-q X]
          [-order-persist X] [-order-quench X] [-order-contact X] [-order-angle X] [-order-horizon X] [-threads N]
          [-seed N]
    mnemo -order-endpoints <dir | list> -order-negatives <dir | list> -order-bend-cost X -out <dir>
          [-order-operating <dir | list>] [-order-shuffles N] [-order-quench X] [-threads N]
    mnemo -strain-response <pairs file> -out <dir> [-threads N]

`-analyze` reads `traj.mnm`, `events.mnm` and `stress.mnm` of a run (`docs/io_formats.md`) and writes the
observables of plan v02, section 7, as CSV files (a run without frames gets the stress table alone):

| File | One row per | Columns |
|---|---|---|
| `msd_two_time.csv` | age t_w and later frame | age_step, age_time, step, time, lag_time, msd_beads, msd_chains |
| `msd.csv` | lag | lag_steps, lag_time, origins, msd_beads, msd_chains |
| `bond_survival.csv` | bond lifetime at which bonds ended | lifetime_steps, lifetime_time, at_risk, ended, survival |
| `bond_memory.csv` | age t_w and lag t | age_step, age_time, lag_steps, lag_time, bonds, continuous, occupancy |
| `order.csv` | frame | step, time, o_motifs, s, oo_edges, singlets, ladders, rings, mean_length, max_length, straightness, chains_per_ladder, blocked_ends, free_ends, lambda_global, lambda_global_baseline, lambda_local, lambda_local_baseline, local_o_count, lambda_all, lambda_all_baseline |
| `ladder_lengths.csv` | frame and length | step, length, ladders (open), rings |
| `phase_densities.csv` | frame | step, time, centre, resultant, dense, dilute, thickness, dense_stickers, dilute_stickers, dense_o, dilute_o |
| `density_profile.csv` | bin along z, averaged over `-frames` | z, rho, rho_stickers, rho_o, s |
| `network.csv` | frame | step, time, edges, free_slots, unbound, one_partner, two_partners, dense_free_slots, dilute_free_slots |
| `overlap_two_time.csv` | age t_w and lag | age_step, age_time, step, time, lag_time, pairs, overlap, pair_msd, dense_pairs, dense_overlap, dense_pair_msd |
| `overlap_ages.csv` | age t_w | age_step, age_time, free_slots, dense_free_slots, tau_c, tau_c_status, dense_tau_c, dense_tau_c_status, tau_c_free_slots, dense_tau_c_free_slots |
| `clusters.csv` | frame | step, time, o_motifs, clusters, largest, largest_lambda, largest_chains, largest_bonds, largest_wraps, qualifying, null_mean_largest, null_q95, null_q99, null_qualifying |
| `cluster_list.csv` | frame and aligned cluster of two or more O motifs | step, time, size, lambda, chains, bonds, wraps |
| `order_event.csv` | run, with `-order-size` | quench_time, contact, angle, size, q, persist, status, t_order, start_step, confirmed, start_size, start_lambda, frames, first_frame, last_frame |
| `components.csv` | frame, with `-order-object component` | step, time, o_motifs, components, largest, largest_ring, largest_edges, largest_chains, largest_pbar2, largest_null_max, largest_oriented, oriented_largest, qualifying |
| `component_list.csv` | frame and O-O component of two or more motifs, with `-order-object component` | step, time, size, ring, edges, chains, pbar2, null_max, oriented |
| `stress_acf.csv` | lag | lag_steps, lag_time, origins, g, integral, g_no_dpd, integral_no_dpd |

Times are in tau0 from the run start. Undefined values are written as `nan`. On a 512-bead run of 101 frames
the whole analysis takes 0.1 s.

## Ages

An age t_w is the time of a frame.
- `-ages` picks the frames by index.
- The default is frames 0, 1, 2, 4, 8, ...: ages evenly spaced in log t_w, as aging studies use.
- The MSD, the bond memory and the overlap all start from the same ages.

## Motion: MSD

- `msd_beads` is the mean over beads of |Δr_i − ΔR|². R is the centre of mass of all beads, so the collective
  drift is taken out. That drift is zero up to rounding under DPD and a random walk under the Langevin control.
  The plan asks to subtract the motion of the droplet as a whole; in a periodic bulk box that is the system's
  centre of mass.
- `msd_chains` is the same for the chains' centres of mass.
- Positions are unwrapped, so no minimum image is needed.
- The frame grid biases the MSD by only q²/2: 5e-7 sigma² at q = 1e-3.
- `msd_two_time.csv` is MSD(t_w, t) from each age to every later frame.
- `msd.csv` averages over up to `-msd-origins` (100) evenly spaced origins at equal lag. That is a stationary
  estimate, meaningful only while the system does not age, such as the liquid of gate P1.

## Memory: bonds

Both bond files come from the event log, so the times are exact to the step. The log ends at the latest of
the checkpoint step, the last frame and the last event.

- **`bond_survival.csv`** is the Kaplan-Meier survival function S(τ) of bond lifetimes.
  - It covers the bonds made during the run.
  - A bond still present at the end of the log counts as censored there.
  - Bonds present when the log starts have no known birth and are left out.
  - The summary line gives the mean lifetime of the ended bonds and the restricted mean, which is the area
    under S up to the last ended lifetime.
- **`bond_memory.csv`** starts from the bonds present after t_w steps. At t_w + t it reports:
  - `continuous`: the fraction not broken since t_w (continuous survival);
  - `occupancy`: the fraction present, with rebinding allowed.

  Lags run 1, 2, 3, 5, 7 x 10^k steps within the run. With no bond at t_w, the fractions are `nan`.

## Network: free sticker slots

`network.csv`, per frame, from the frame's graph. A sticker has two slots and an edge fills one at each end:
- `free_slots` = 1 − E / M for E edges and M motifs: P_u, the unbound fraction of the trap model below;
- `unbound`, `one_partner`, `two_partners`: the fractions of motifs with 0, 1 and 2 partners;
- `dense_free_slots`, `dilute_free_slots`: the fraction of free slots among the stickers in the dense and
  dilute windows of the density profile (Geometry), where the frame holds a slab, otherwise `nan`. In a slab the
  dilute phase's stickers are mostly free and would raise the overall fraction by an offset that has nothing to
  do with the condensate.

Every column is `nan` for a frame without a graph (stickers off).

**Why: the trap model of condensate aging** (Takaki, Jawerth, Popović and Jülicher, PRX Life 1, 013006, 2023).
Cross-links bind with energies E drawn from ρ(E) ∝ exp(−β₀E) and leave a trap at rate Γ₀ exp(−βE). For
α = β₀/β < 1 there is no equilibrium: the unbound fraction decays as P_u ∝ t^(α−1), and the condensate is a
Maxwell fluid with viscosity η₀/P_u, so its relaxation time τ_c = η₀ / (G₀ P_u) grows as t_w^(1−α). The model
imposes ρ(E); its authors name the microscopic network model it lacks as open, and it cannot give the aging
exponents above 1 measured for PGL-3. Here P_u is measured, so the model's link between τ_c and P_u can be
tested (Overlap).

## Overlap of pair distances

The two-time overlap of Takaki and Thirumalai (PNAS 121, e2409973121, 2024, eqs. 3, 6 and 7), over the pairs of
beads, within and between chains, that are not bonded neighbours:
- `overlap` F(t_w, t): the fraction of pairs whose distance R_ij = |r_i − r_j| changed by less than σ between
  t_w and t (their threshold);
- `pair_msd`: the mean of (R_ij(t) − R_ij(t_w))², their pair MSD;
- `dense_*`: the same over the pairs whose two beads both lie in the dense window at t_w, the core of a slab.
  An age without a slab has none (`dense_pairs` 0, `nan`).

Distances use the minimum image, which changes continuously as beads move, so the overlap does not see the
drift of the system or where a chain crosses the boundary.

**Lags.** Each comparison is a pass over all N (N − 1) / 2 pairs, so it is made at 1, 2, 3, 5, 7, 10, 20, ...
frames from each age, not at every later frame. 4096 beads, 251 frames and 9 ages took 7 s on 2 threads
(`-threads`). The pass runs in fixed blocks, so the rows do not depend on the thread count.

**τ_c.** `overlap_ages.csv` gives, per age, the time at which the overlap first reaches 1/e. Between the last
lag above 1/e and the first at or below it, ln(−ln F) is interpolated linearly in ln τ. That is exact for a
stretched exponential exp[−(τ/τ_c)^β] with any β, so `tau_c` is the τ_c of the fits Takaki and Thirumalai
make with β fixed. `tau_c_status` is:
- `found`;
- `beyond_last_lag`: F stayed above 1/e at every lag, so τ_c is longer than the run allows from this age;
- `before_first_lag`: F was already at or below 1/e at the first lag, so frames are too sparse to resolve it;
- `no_data`.

The aging exponent μ of τ_c ∝ t_w^μ is a fit to the ages with `found`, left to the reader. Mind which age
counts as 0: after `-from`, t_w runs from the quench, not from the step counter's zero.

**The trap-model test.** `tau_c_free_slots` = τ_c P_u is constant in the trap model, since τ_c = η₀ / (G₀ P_u).
A τ_c that grows while τ_c P_u grows with it is aging that the loss of free slots does not explain. Two caveats:
- The model's τ_c is the Maxwell time of the stress. The overlap's τ_c is structural; in the model both go as
  1/P_u, since the diffusion coefficient there is D₀ P_u (its eq. 18).
- In a slab, use the dense columns: the slab core's τ_c with the slab core's P_u.

In the λ = 0 slab probe of the pilot system (eps_dd 6, below), which holds no dense phase, τ_c stayed between 6.8 and
9.2 τ0 from t_w = 40 to 640 τ0, with P_u from 0.32 to 0.38: a fluid that does not age. Before t_w = 40 the
overlap was below 1/e at the first lag, 5 τ0 (`before_first_lag`).

## Order: ladders and Q

**s and ladders.**
- `s` is the fraction of O motifs.
- An O ladder is a component of the graph of O–O edges. With two partners per motif, each is an open path or
  a closed ring.
  - `singlets`: O motifs without an O–O edge.
  - `ladders`: open paths of two or more motifs.
  - `rings`: closed ones.
- `mean_length` and `max_length` count motifs in the open ladders.
- `straightness` is the mean, over the interior motifs of ladders, of −e_prev·e_next, where e is the unit
  separation of neighbouring stickers. It is 1 for a straight ladder, which the U_3 term favours.
- `chains_per_ladder` is the number of distinct chains a ladder joins; an O ladder is a multifunctional
  junction.
- `blocked_ends` and `free_ends` count ladder ends whose other partner slot holds a D motif or is empty. A D
  motif at an end stops the ladder from growing (plan v02, section 5).

**Q.** Each λ is the largest eigenvalue of Q = <t t − I/3>, with t the unit direction of a motif from its first
bead to its last.
- `lambda_global` is taken over all O motifs.
- `lambda_local` is taken around each O motif, over the O motifs whose stickers lie within `-order-radius`
  (2 sigma) of its own, then averaged over the O motifs.
- `local_o_count` is the mean size of that neighbourhood: the local O density, which the plan asks to report
  next to Q so that a few motifs do not pass for order.

**Baselines.** Each λ has a baseline: the same eigenvalue for as many isotropic random directions, by Monte
Carlo (1000 samples, with a seed fixed per count). It is 2/3 for one direction, 0.41 for 2, 0.18 for 10 and
0.055 for 100. Read λ against its baseline, never against zero.

**`lambda_all`** is Q over every motif, D and O: the orientation the backbone itself carries. The lattice
start lays the chains along rows, so it starts at 2/3. In a sticker-free melt of 4096 beads it was:

| time (tau0) | 0 | 40 | 80 | 120 | 200 |
|---|---:|---:|---:|---:|---:|
| `lambda_all` | 0.666 | 0.234 | 0.133 | 0.085 | 0.043 |

Its baseline is 0.024, so 200 tau0 is not yet enough. Switch stickers on (`-from` a melt checkpoint) only once
`lambda_all` is at its baseline. Otherwise the O motifs that form inherit the lattice's alignment: in a run
with stickers from the lattice start, `lambda_global` was still 0.37 after 50 tau0, against 0.038 at random.

## Order events: aligned clusters and T_order

The question is when an ordered aggregate first appears and stays. T_order is that time in one run; its
distribution over replicas is what `-order-survival` estimates.

**Aligned contacts.** The nodes are the O motifs. Two are in contact when:
- their stickers lie closer than `-order-contact` (default: the run's R_link, `-link-r0`, 1.5 σ), by the
  minimum image;
- their directions, from first to last bead, are at most `-order-angle` (30°) apart as lines: |t_a·t_b| ≥ cos θ_c,
  so antiparallel motifs count.

No bond is needed. An aligned stack that the sticker graph has not linked is order too, and a bonded pair that is
not aligned is not.

**Clusters.** A cluster is a connected component of the aligned contacts. Each has:
- `size` n, in O motifs;
- `lambda`: λ_max of Q over its members (2/3 when they are all parallel);
- `chains`: the distinct chains among its members;
- `bonds`: the sticker edges with both ends in it;
- `wraps`: the axes along which it closes on itself around the periodic box, which makes it a percolating
  cluster. The cluster is unwrapped along its contacts from its first member. A contact that leads back to a
  motif already placed, but more than half a box length from where it was placed, closes a loop around the box.
  Every loop that winds around the box is a sum of such ones, so the result does not depend on the order of the
  walk.

Candidate pairs come from a cell list of the O stickers, so a frame costs O(N_O). A sheared (tilted) box is
refused.

**Null.** In each frame the directions of the O motifs are dealt out again at random among them,
`-order-shuffles` times (20), with the positions kept, and the clusters are found again.
- `null_mean_largest` is the mean size of the largest cluster over the shuffles.
- `null_q95` and `null_q99` are the smallest sizes at or above 95 % and 99 % of the shuffles' largest clusters.
  With fewer than 100 shuffles, `null_q99` is their maximum.
- `null_qualifying` is the fraction of shuffles in which the frame would qualify (below): the rate at which the
  thresholds fire by chance on these positions.

The null asks whether neighbours are more aligned than the same positions with the same set of directions give
by chance. Shuffle k of a frame draws from stream k of a generator seeded with the frame's step, so the null is
reproducible.

**Thresholds, from a control.** An order event needs a cluster of at least n_c = `-order-size` O motifs with
λ ≥ Q_c = `-order-q`, kept for Δt_persist = `-order-persist`. These three numbers come from a T6-like control run
in training and are fixed before the runs they are applied to: A_OO = 1 (`-a0 1`) and ε3 = κ_s = 0, which keep the
O motifs and their bonds but give alignment no reward. `-analyze` seeks no event without `-order-size`.

`mnemo -order-thresholds <control runs> -out <dir>` applies the rule chosen on 31 Oct 2026 to the training runs of
the control, over every frame after the quench:
- n_c = 1 + the smallest size at or above 99 % of the frames' largest aligned clusters (at least 2);
- Q_c = 0. The report gives λ of the control's clusters of n_c or more O motifs (their 5 % point and median), to
  show whether the control makes curved clusters that a Q_c would separate;
- Δt_persist = the smallest duration at or above 99 % of the windows at n_c, followed without a limit (windows
  still open at the last frame count with the duration seen).

It then applies these thresholds to the same runs as `-order-survival` would. The fraction of runs with an event
by T_obs is the control's false-alarm rate, with its Wilson interval, and should be 5 % or less. The 99 % points
are per frame and per window, while the false alarm is per run. A run with many windows can therefore fire more
often than 1 %, so the report also gives the least Δt_persist that keeps the rate at or below 5 % (the longest window
plus one frame interval, at most). That value is not applied by itself.

| File | Contents |
|---|---|
| `thresholds.in` | `-order-size`, `-order-q`, `-order-persist`, `-order-contact`, `-order-angle` (and `-order-quench`, `-order-horizon` when given) as arg-file lines, to pass with `-a` to `-order-survival` and `-analyze` |
| `thresholds.csv` | runs, frames, largest_q99, size, q, windows, open_windows, persist, t_obs, false_alarm_runs, false_alarms, false_alarm_rate, wilson_low, wilson_high, check, persist_for_5pct, large_clusters, lambda_q05, lambda_q50, contact, angle |
| `largest_sizes.csv` | size, frames: the frames by the size of their largest cluster |
| `windows.csv` | run, start_step, start, duration, open, start_size, start_lambda: every window at n_c |

**Persistence and T_order.** Frames are followed from the quench: `-order-quench`, by default the start of the
run, which after `-from` is the checkpoint it started from.
- A frame qualifies when it holds a qualifying cluster (`qualifying` counts them).
- A window opens on a qualifying cluster. It goes on to the next frame when a qualifying cluster there keeps at
  least half of the window's members; when two do, the one that keeps the most. Members may turn over, so a
  ladder that grows at one end and loses motifs at the other keeps its window.
- Windows that go on with the same cluster share their future, so only the earliest of them is kept.
- T_order is the start of the first window that lasts Δt_persist, from the quench; `confirmed` is the frame at
  which it had.
- Without such a window the run is censored at t_end − Δt_persist: the latest start a window could have had and
  still been seen. A run shorter than Δt_persist after the quench gets a negative time and tells nothing.

Persistence is checked between successive frames only, so Δt_persist should span several frame intervals, and
T_order is known to one interval.

**`-order-survival`** reads the trajectories of a set of replicas. These are the subdirectories of a directory
that hold a traj.mnm, or the directories a file lists, one per line, with # comments, relative to the file. It
applies one set of thresholds to every run. It refuses runs whose contact distances (their `-link-r0`) differ,
unless `-order-contact` sets one. Runs are read in parallel (`-threads`).

| File | One row per | Columns |
|---|---|---|
| `order_events.csv` | run | run, status, t_order, quench_time, start_step, confirmed, start_size, start_lambda, frames, first_frame, last_frame, follow_up |
| `order_survival.csv` | time with an event or a censoring | time, at_risk, events, censored, survival |
| `order_summary.csv` | (one row) | runs, used, events, censored, contact, angle, size, q, persist, horizon, probability, probability_low, probability_high, wilson_low, wilson_high, restricted_mean, restricted_mean_low, restricted_mean_high, resamples, seed |

- `status` is `event`, `censored`, `short` (shorter than Δt_persist after the quench) or `no_frames`. The last two
  are left out of the survival. `t_order` is T_order or the censoring time, and `follow_up` is t_end − Δt_persist.
- S(t) is the Kaplan-Meier estimate. A censoring at the time of an event is still at risk then, the usual
  convention.
- T_obs is `-order-horizon`, by default the shortest follow-up of the runs, events or not, so that it is fixed by
  the protocol and not by the outcomes.
- `probability` is P(T_order ≤ T_obs) = 1 − S(T_obs), with the 95 % percentile bootstrap over the runs (2000
  resamples, `-seed`).
- `wilson_low` and `wilson_high`: when no run is censored before T_obs, P is a plain proportion of the runs, and
  its Wilson interval is the one to read with few runs. The bootstrap interval collapses to a point when every run
  agrees: none of 8 gives [0, 0] by bootstrap and [0, 0.32] by Wilson.
- `restricted_mean` is the area under S up to T_obs, the mean of min(T_order, T_obs), with its bootstrap interval.

## O-O components and the endpoint family

The aligned clusters were the pre-registered object of the h2 check (6 Nov 2026), and on the h2 model they fire at
every dg0: the control's background, n_c 2 to 4, lies below the model's own sub-critical ladders. The dg0 grid of
7 Nov 2026 develops the endpoint on O-O components instead, from a family and a selection rule that its MANIFEST
fixed before its runs (proposal v2). This section is that family and rule as the code applies them.

**Components.** The nodes are the O motifs and the edges the O-O sticker edges of the frame's graph. A component is
a connected component; with at most two partners per motif it is an open path (a ladder) or a ring. Its size is
its number of motifs, and an O motif without an O-O edge is a component of one. Each component has:
- `edges`: size − 1 on a path, size on a ring;
- `chains`: the distinct chains among its members;
- `pbar2`: P̄2, the mean over its edges of P2(t_a·t_b) = (3 (t_a·t_b)² − 1) / 2, where t is the unit direction of a
  motif from its first to its last bead (unwrapped positions). It is 1 when bonded neighbours are parallel or
  antiparallel, 0 on average for random directions, and −1/2 when they are perpendicular;
- `null_max`: the largest P̄2 of the same edges over the shuffles of the frame's null;
- `oriented`: P̄2 > null_max, strictly. Without an edge, or without shuffles, P̄2 or the null is NaN and the test
  fails.

**Null.** As for the aligned clusters, the directions of all the frame's O motifs are dealt out again at random
`-order-shuffles` times (20), with the graph kept. Shuffle k draws from stream k of a generator seeded with the
frame's step; `analysis/shuffle.hpp` deals for both nulls. The test is a one-sided permutation test of each
component at level 1/21 (4.8 %). The observed P̄2 and the shuffles' P̄2 go through one sum, so a deal that gives a
component its own directions back gives its own P̄2 to the last bit, and the strict test fails on it. This is what
happens when every direction is the same, as at the lattice start.

**Windows.** The qualifying objects are the oriented components of at least L motifs. The tracker is that of the
order events, unchanged: a window goes on with the qualifying object that keeps the most of its members, if that
is at least half of them, and of windows that go on with the same object only the earliest is kept. Windows are
numbered in the order they open (`id`, those of one frame in the order of their objects). After each frame the
tracker tells which window holds each qualifying object.

**E(L, Δt)** is the first window of an oriented component of at least L motifs that lasts at least Δt. T_order is
its start from the quench, and a run without one is censored at t_end − Δt. The family is L ∈ {16, 24, 32, 48, 64}
× Δt ∈ {0, 200, 500, 1000, 2000} τ0.

For each L the windows are followed once, without a limit, and the event of every Δt is read off them: of the
windows that lasted Δt, the one opened first. A tracker with that Δt finds the same window. It stops at the first
frame at which an open window has lasted Δt and takes the oldest open window there; until then its windows are the
same.

**Birth.** The birth of a window at L is the start of the window that held its first component in a second tracker,
of components of 3 or more motifs with no orientation test. The growth time is T_order − birth. The test is left out
because at 3 motifs (2 edges) the largest of 20 shuffles is a coarse bar, and failing it would cut the history of a
component that is still forming. The birth is reported, not a gate.

**References, defined by s and not by the endpoint.**
- s per frame is the O motifs over all motifs, from the frame's graph. The package runs write a frame with every
  thermo row.
- s̄ is the mean of s over K consecutive frames, with K = 500 τ0 over the frame interval (50 at 10 τ0), as the
  prototype `s_t_replicas.py` takes it. The frames must be evenly spaced.
- s_iso = 1 / (1 + e^(dg0 + c)), with c = `-order-bend-cost`. For the v03 motif (κ_d 1, κ_o 3) c = 3.6 kT, the
  g_eff − dg0 of the dg0 scan of 4 Nov 2026.

| Group | Definition |
|---|---|
| `neg1` | a run of `-order-negatives` (the matched control) |
| `neg2` | a model run whose s̄ never exceeds s_iso + 0.02 |
| `pos` | a model run whose s̄ exceeds s_iso + 0.05 at some time, and whose last window (the last 500 τ0) is above s_iso + 0.02 |
| `unclassified` | every other model run, and a run shorter than one window |

**Criteria.** Each endpoint is judged over the usable runs: those with frames after the quench and an event or a
censoring time of 0 or more.
1. Background: no event on neg1.
2. Specificity: events on at most 5 % of neg2, all dg0 pooled.
3. Sensitivity: events on at least 90 % of pos.
4. Commitment: consider the events on model runs that are followed for at least 5000 τ0 after their confirmation,
   the frame at which the window had lasted Δt (T_order + Δt). At most 5 % of them may be followed by a later
   frame, up to the end of the run, in which the run's largest component, oriented or not, is below L/2.

A criterion with no run to test it on (no neg2 run, say, or no followed event) is not met. Rates are compared with a
relative tolerance of 1e-12, so that 1 of 20 is 5 %. The endpoint chosen is the one with the smallest L, then the
smallest Δt, that meets all four.

**`-order-endpoints`** reads the model runs (a directory or a list, as for `-order-survival`) and the matched-control
runs of `-order-negatives`, in parallel (`-threads`). It needs `-order-bend-cost`, and it refuses a run that is
listed twice. It cannot see that two directories hold the same trajectory: the grid's r00–r03 at dg0 0 and +0.5
continue h2 branches, so list only one of each pair. 48 runs of 2001 frames take 5 s on 8 threads.

| File | One row per | Columns |
|---|---|---|
| `endpoint_runs.csv` | run | run, group, dg0, s_iso, frames, first_frame, last_frame, sbar_frames, sbar_max, sbar_last, largest_max |
| `endpoint_events.csv` | run and endpoint | run, group, size, persist, status, t_order, start_step, confirmed, start_size, start_pbar2, birth, growth, follow_up, followed, fall, double_window |
| `endpoint_family.csv` | endpoint | size, persist, neg1_runs, neg1_events, neg1_wilson_high, neg2_runs, neg2_events, neg2_rate, neg2_wilson_low, neg2_wilson_high, pos_runs, pos_events, pos_rate, pos_wilson_low, pos_wilson_high, unclassified_runs, unclassified_events, model_events, same_window, followed, fell, fall_rate, fall_wilson_high, background, specificity, sensitivity, commitment, meets, chosen |
| `largest_components.csv` | run and frame | run, step, time, o_motifs, s, multiple, in_three, largest, largest_ring, largest_pbar2, largest_null_max, oriented_largest |

- `status` is as in `-order-survival`. `follow_up` is t_end − confirmed, and `fall` is the first frame after the
  confirmation whose largest component is below L/2.
- `double_window` compares E(L, 2Δt) with E(L, Δt): `same` window, `other`, or `none` when E(L, 2Δt) has no event.
  It is empty without an event. `same_window` counts the model events with `same`.
- `largest_components.csv` holds what the dt test of the MANIFEST compares: s(t), the motifs in components of 3 or
  more (`in_three`), and T(16), the first frame with `largest` 16 or more.

**`-order-object component`** makes `-analyze` and `-order-survival` follow oriented O-O components, with
`-order-size` as L and `-order-persist` as Δt. `-order-q` must then be 0 and `-order-shuffles` at least 1, and
`-order-thresholds` refuses it.
- `-analyze` writes components.csv and component_list.csv. Its order_event.csv has the columns quench_time, object,
  shuffles, size, persist, status, t_order, start_step, confirmed, start_size, start_pbar2, frames, first_frame,
  last_frame, and its aligned-cluster tables then seek no event.
- `-order-survival` writes `start_pbar2` in place of `start_lambda`. Its summary has object and shuffles in place of
  contact, angle and q.

The default, `aligned`, leaves every output as it was: on h2 branches, the files of `-analyze`, `-order-survival` and
`-order-thresholds` are byte-identical to those of commit 110e85d.

**Checks on the 48 h2 branches (7 Nov 2026).**
- The largest component of every frame equals that of the Python prototype (`ladder_passage.py` on
  ladder_lengths.csv), 96,048 frames.
- s per frame equals the logs' O frac to its 4 decimals.
- `-order-survival -order-object component` and `-order-endpoints` give the same events for 24 runs × L 16 and 48
  × Δt 0, 500 and 2000.

## Rule v3: commitment at the operating dg0

On the dg0 grid no endpoint met the four criteria (record of 12 Nov 2026). Proposal v3 of the same day, as approved,
keeps the family, the references and criteria 1-3, and changes criterion 4 alone. The revised criterion is judged on
fresh runs, grid 2, given with `-order-operating`. These runs join the model runs for criteria 1-3, which stay pooled
over every development run (family_table, endpoint_family.csv, the columns background, specificity and
sensitivity).

- **Followed event:** an event with at least 5000 τ0 of frames after its confirmation (T_order + Δt), as in v2.
- **Sustained fall:** K frames in a row after the confirmation in which the largest O-O component, oriented or not,
  is below L/2.
  - K is the frames of the s̄ window: 500 τ0 over the frame interval, 50 at 10 τ0.
  - The frames are those strictly after the confirmation, up to the end of the run. The stretch must lie within
    the run, and it may end with it.
- **Operating dg0:** a dg0 d of the operating runs is operating for E when both hold:
  - (a) E has followed events on at least half of the usable runs at d;
  - (b) at most 5 % of those followed events have a sustained fall. With 8 to 19 followed events this means none.
- **d*(E)** is the highest d such that it and every lower dg0 of the operating runs are operating. E has no d* when
  the lowest dg0 is not operating; `highest` is the highest operating dg0 on its own.
- **Choice:** the smallest L, then the smallest Δt, among the endpoints that meet criteria 1-3 and have a d*: the
  endpoint first, its d* after. The pilot runs at that d*, and the endpoint holds at dg0 ≤ d* only.
  - The command notes a choice with L ≥ 32, which the proposal has discussed before it is locked.

Without `-order-operating` the command applies rule v2 and writes nothing more. On the development runs of 12 Nov its
four tables are byte-identical to those of commit c0fb091. With it, three more tables are written:

| File | One row per | Columns |
|---|---|---|
| `endpoint_operating.csv` | endpoint and dg0 of the operating runs | size, persist, dg0, runs, events, followed, sustained, single, falls_k20, falls_k100, falls_median, a, b, operating, d_star, highest, s_iso_d_star, criteria_1_3, chosen |
| `endpoint_operating_events.csv` | event on an operating run | run, dg0, size, persist, t_order, confirmed, followed, frames_after, below, below_share, longest, stretch, sustained, median_below, final_size |
| `endpoint_by_dg0.csv` | endpoint, dg0, operating or not, and group | size, persist, dg0, operating, group, runs, events |

Notes on the columns:
- `sustained`, `single`, `falls_k20`, `falls_k100` and `falls_median` count the followed events:
  - `sustained`: with a stretch of K frames below L/2;
  - `single`: with any frame below L/2 (the fall of rule v2);
  - `falls_k20` and `falls_k100`: with a stretch of 20 or 100 frames;
  - `falls_median`: with a window of K frames whose median largest component is below L/2. For an even K the median
    is the mean of the two middle values.
- `longest` in the events table gives the count for any other K.
- `endpoint_by_dg0.csv` gives criterion 3 by dg0 (the `pos` rows) and the events of unclassified runs.
- s_iso at d* is reported. The design's W is 42.5 s_iso for set h2, and the record gives it.

**Check on the seen data (12 Nov 2026).** Grid 1 was given as the operating set; this only checks the code and locks
nothing. The table equals the Python reference v3_on_seen_data.py in every cell (25 endpoints × 6 dg0, criteria 1-3,
d*), and the side reports equal those of v3_fall_lengths.py. Rule v3 chooses E(16, 0) with d* = +0.1 there, as the
proposal states.

## Geometry: density profile

Plan v02, section 6, uses a slab (or a droplet) only to measure the density of the dense phase and for gate
P4. The profile runs along z, the long edge of a slab box (`-start=slab`, `-box-ratio`, README).

**Centre.** A slab drifts, and the periodic boundary may cut it in two, so a plain mean of z is no centre.
The circular mean (Bai and Breen 2008) is:
- each bead's z, wrapped into [0, lz), becomes the angle θ = 2π z / lz;
- the unit vectors (cos θ, sin θ) are averaged;
- the angle of the mean maps back to the centre z_c in [0, lz) (`centre`).

Beads spread evenly over the box add nothing to the mean on average, so the dilute phase does not pull the
centre. `resultant`, the length of the mean vector, tells a slab from none:
- sin(πw/lz) / (πw/lz) for a uniform slab of thickness w: 0.83 for a third of the box, 0.95 for a sixth;
- sqrt(π) / (2 sqrt(N)) = 0.886 / sqrt(N) on average for N beads spread over the whole box. Near that the
  centre is noise: there is no slab.

The largest dense cluster would find the slab too, but it needs a contact cutoff and a cluster search, and
gives the same centre while there is one slab.

**Profile.** Heights are shifted so that the centre sits at lz/2 and wrapped: s = (z − z_c + lz/2) mod lz.
- The box is cut into round(lz / `-profile-bin`) bins (0.5 σ by default). A bin's density is its count over
  lx ly times its width.
- `z` is the middle of a bin measured from the centre, from −lz/2 to lz/2.
- `rho`: beads; `rho_stickers`: sticker beads, one per motif; `rho_o`: sticker beads of O motifs; `s`:
  rho_o / rho_stickers, the O fraction at that height (`nan` where there is no sticker).
- The profile is averaged over the frames `-frames` selects, all by default. Leave out the start: the slab
  start is aligned like the lattice start, and a block denser than the dense phase bursts. In the pilot
  system the burst's collective flow raised the kinetic temperature to 2.6 within 4 tau0, with DPD friction
  1 or 20 alike: a pair thermostat that keeps momentum does not damp a collective flow.
- It integrates to the bead count: Σ rho lx ly width = N.

**Phase densities**, per frame in `phase_densities.csv`:
- `dense`: the bead density within w_d/2 of the centre (`-dense-window` w_d);
- `dilute`: the bead density farther than (lz − w_v)/2 from it: the window of width w_v (`-dilute-window`)
  centred on the plane farthest from the slab, through the periodic boundary;
- `dense_stickers`, `dilute_stickers`, `dense_o`, `dilute_o`: the same for sticker beads and for O sticker
  beads;
- `thickness`: the equimolar (Gibbs) thickness (N / (lx ly) − ρ_v lz) / (ρ_d − ρ_v), the slab with sharp
  edges at the two densities that holds every bead.

Both windows are lz/6 wide by default. That fits a slab of about a third of the box, with lz/12 (4.2 σ at
lz = 50.7) between the dense window and each interface. They are counted from the beads, not from the bins,
and must not overlap. Check against the averaged profile and `thickness` that the dense window lies in the
slab's plateau and the dilute window clear of the interfaces; set the widths otherwise. Without a slab the
windows differ by noise alone, so `thickness` is `nan` unless the dense window is more than twice as dense
as the dilute one. The noise is biased, too: the centre then follows the largest density fluctuation along
z, so the dense window reads high and the dilute one low by about 2 R ρ̄ (R the resultant, ρ̄ the mean
density). In an evenly filled box of 4096 beads at 0.2833 they read 0.2894 and 0.2752 at R = 0.013 (means
over 400 frames).

**Interface.** The summary line fits ρ(u) = (ρ_d + ρ_v)/2 − (ρ_d − ρ_v)/2 tanh((u − u_0)/d) to the averaged
profile folded about the centre, u = |z|, with ρ_d and ρ_v the averaged window densities.
- With the plateaus fixed the fit is linear: atanh(−y) = (u − u_0)/d for y = (2ρ − ρ_d − ρ_v) / (ρ_d − ρ_v).
  It is a least-squares line over the bins with |y| < 0.8, the interfaces, leaving out the plateaus, where
  atanh turns noise into large values.
- `half-thickness` u_0 is the midpoint; `width` d gives a 10-90 width of 2.197 d.
- Bins smooth the interface: on a synthetic tanh profile with d = 1.5 and bins of 0.5 σ, the fit gave
  d = 1.511 and u_0 = 8.0007 for 8.
- There is no fit without a slab (the rule of `thickness`), or with fewer than 3 interface bins.
- A tanh profile has its midpoint on the equimolar surface. A fit whose u_0 lies farther than max(d, bin
  width) from half the equimolar thickness describes a profile of another shape, and is dropped too. The
  layers of the slab start do that: bins of 0.5 σ across layers 1.06 σ apart alternate between full and
  nearly empty, and the four that passed as interface in the pilot's start gave u_0 = 5.26 against 8.45.

**The pilot system at the default sticker parameters** (eps_dd = eps_do = 2, eps_oo = 4, dg0 = 2,
g_bind = 0, kT = 1) holds no slab. Its 128 chains as a block at 0.85 in the middle third of a box three
times longer than wide (overall 0.2833):

| time (tau0) | 0 | 2.5 | 5 | 10 | 25 | 100 | 250-1250 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `resultant` | 0.83 | 0.52 | 0.09 | 0.30 | 0.02 | 0.02 | 0.013 |
| `dense` | 0.85 | 0.54 | 0.33 | 0.50 | 0.28 | 0.29 | 0.289 |
| `dilute` | 0 | 0 | 0.28 | 0.18 | 0.28 | 0.28 | 0.275 |

The block burst within 5 tau0; at 10-20 tau0 the two expansion fronts met through the periodic boundary and
piled up there (the centre moved to the boundary); from 100 tau0 on the box was even, at the noise of 4096
beads (0.886 / sqrt(4096) = 0.014; the last column is a mean over 400 frames). The same start without
stickers followed the same course within the noise. In a box eight times longer (overall 0.106) the fronts'
pile-up reached 0.35 at 37.5 tau0 and spread out again, and between 200 and 300 tau0 the density still
sloshed along the box (resultant from 0.01 to 0.23) without a slab. These parameters thus hold no dense
phase near 0.3; whether they hold a sparser one needs a longer run, once the sloshing has died out.

Stronger stickers did not hold one either. With every motif D (no switching) and eps_dd = eps_do = 6 or 9
(eps_oo 8 or 11), a block at 0.6 in the middle third of a box of overall density 0.2 spread over the box:
over 1250 tau0 the dense and dilute windows read 0.213 and 0.187 at 6, and 0.214 and 0.192 at 9, where 455 of
the 512 possible edges were present at the end and bonds lived 850 tau0 on average (Kaplan-Meier restricted
mean). The network forms, but with athermal spacers it swells to fill the box rather than condense.

**With the attraction** (`-attraction`, README) the chains condense. Sticker-free, from a slab start at 0.85 under
Langevin (γ = 1), in the same box (128 chains of 32, overall 0.2, box ratio 3), the means over 1000-1250 tau0:

| λ | 0.3 | 0.4 | 0.5 | 0.65 | 0.8 |
|---|---:|---:|---:|---:|---:|
| `dense` | 0.23 | 0.27 | 0.36 | 0.51 | 0.66 |
| `dilute` | 0.18 | 0.05 | 0.009 | 0 | 0 |

That is not yet coexistence. A slab start swells to a minimum near 300 tau0 (0.41 at λ = 0.8) and then contracts for
about a thousand tau0. Continued to 2500 tau0, λ = 0.65 and 0.8 level off from 1500 tau0 at 0.70 and 0.80 (± 0.01
from frame to frame), with an empty dilute phase and slabs 16 and 14 σ thick. At λ = 0.3 there is no slab; 0.4 and
0.5 need longer runs.

Stickers switched on inside these slabs (`-from` their 1250 tau0 checkpoints, 1250 tau0 more) keep them dense and add
a little. Means over 2250-2500 tau0, against the sticker-free slab continued over the same time:

| λ | no stickers | eps_dd = eps_do = 6, eps_oo = 8, no switching | pilot set (2, 2, 4, switching at 0.01) |
|---|---:|---:|---:|
| 0.65 | 0.706 | 0.739 (464 of 512 edges) | 0.726 (218 edges) |
| 0.8 | 0.803 | 0.824 (472 edges) | 0.815 (246 edges) |

So the swelling at λ = 0 comes from the missing cohesion between the beads, not from the network.

A slab start at 0.6 behaves worse. Its bonds start 1.19 σ long; under DPD the heat they release burst every slab, and
the sticker network that formed in the expanded state held it there. At λ = 0.8 that gel collapsed only between 750
and 1250 tau0 (to 0.80). Start a slab near the dense phase's density, or from a condensed checkpoint.

## Stress: G(t) of a stationary stretch

From stress.mnm (`docs/stress.md`), when the run wrote it:

    G(t) = (V / kT) [ (1/5) sum over ab = xy, xz, yz of <P_ab(0) P_ab(t)>
                      + (1/30) sum over ab = xy, xz, yz of <N_ab(0) N_ab(t)> ],    N_ab = P_aa - P_bb

- The average over the five independent components of the traceless stress: the three shear components, and
  the normal-stress differences, of which two are independent (they add up to zero); the weights 1/30 make it
  the isotropic average. In an isotropic liquid each shear component and each N_ab / 2 has the same
  correlation, so at lag 0 the shear and normal parts split 3/5 : 2/5 (39.96 : 26.12 of 66.08 in a melt of 512
  beads). The sign of P = -sigma drops out of the products.
- `<.>` averages over every row of the stretch as time origin. The products are taken as they are, which
  estimates G(t) without bias when every traceless component averages to zero, as in a stationary isotropic
  liquid.
- The stretch starts `-stress-skip` tau0 after the first row (default 0) and leaves out a run's first row, whose
  DPD part averages no step. Lags: every row up to 128 rows, then 5 % apart, up to `-stress-lag` tau0 (default:
  a quarter of the stretch).
- `integral` is the trapezoid integral of G from lag 0. It is not a zero-shear viscosity unless G has decayed
  well within the lag and the stretch, and plan v02 (section 7) asks to call it the integral up to its cutoff.
- `g` is the whole momentum flux, `g_no_dpd` leaves out the DPD part. The DPD part is white noise averaged over
  the row interval (`docs/stress.md`): it adds a spike at lag 0 that depends on `-stress-every`, while its area
  in `integral` does not. Read the shape of G(t) in `g_no_dpd`.
- A warning is printed when a traceless component's mean over the stretch is 4 block errors from zero or a tenth
  of its mean square: the stretch is not stationary (a lattice start's alignment still relaxing, a quench), or too
  short, and G(t) holds that mean squared at every lag. Over 5-50 tau0 after the lattice start, a 512-bead melt
  still had N_xy and N_xz at -0.5 (20 % of their mean squares), and G at lags of 2.5 and 22.5 tau0 was 15 and 8;
  over 400-600 tau0 nothing was flagged and G at those lags was 0.6 and 0.2 (with a noise of a few tenths).

**Only where the system does not age.** A stationary autocorrelation is the linear response only in equilibrium.
Plan v02, section 7, forbids Green-Kubo for an aging system: there G(t, t_w) comes from step strain at several
ages. Use this table for the liquid before the quench (gate P1), from a stretch that the checks above accept.

## Step strain: G(t_w + t, t_w)

The branches come from `-run -from` with `-strain-axis` and `-strain-hencky` (`docs/stress.md`, "Step strain"): at an
age t_w, a branch +E and a branch -E from the same checkpoint with the main run's seed, so that all three share the
random numbers of DPD and of the reactions, each writing a stress row every 10 steps and a frame every 10 tau0. The
main run, which goes on without strain, writes its stress rows from its start (`-continue` cannot add them later).

`-strain-response FILE` reads the pairs FILE lists, one per line, # comments, paths relative to FILE:

    plus  minus  zero  label  group

- `plus`, `minus`: the branches. Their arg.in must have E > 0 and -E along one axis, and they must start at one step.
- `zero`: the run they branched from, read over the branches' span (its stress rows give N0, its frames the
  comparison); `-` when there is none, as in the validation in equilibrium.
- `label`: the replica. The bootstrap resamples labels, since the pairs of one replica (axes, ages, branch points) are
  not independent.
- `group`: the pairs that make one curve, with one |E|. A group `a/b` counts in `a` too, so `tw1e4/O` and `tw1e4/U`
  give the curves of both groups and of the age pooled.

A pair whose branch has no stress.mnm (a strain refused because a bond reached its limit, or a branch that did not
run) is left out with that reason. Other mismatches stop the command.

**Estimate.** For each pair, N = P_aa - (P_bb + P_cc) / 2 along its strain axis, without the DPD part, and its mean over
the rows the branches share in each lag bin:

    G = -(N+ - N-) / (6E),    G_dpd the same with the DPD part,    G_even = -[(N+ + N-) / 2 - N0] / (3E)

G_even uses the rows all three share. Bins: every row before 0.5 tau0 on its own (they carry the bond vibration,
sampled once a row, and serve the validation; plan analyses report from 0.5 tau0), then [0.5 2^k, 0.5 2^(k+1)) tau0
up to the end of the branches. Each curve averages its pairs bin by bin; the interval holds the 2.5 % and 97.5 %
quantiles of 2000 bootstrap resamples of the labels, and `g_se` is their standard deviation.

| File | One row per | Columns |
|---|---|---|
| `strain_response.csv` | curve and bin | group, hencky, bin, single_row, lag_lo, lag_hi, lag, pairs, replicas, g, g_low, g_high, g_se, g_dpd, g_dpd_low, g_dpd_high, even_pairs, g_even, g_even_low, g_even_high |
| `strain_pairs.csv` | pair and bin; one row for a pair left out | line, label, group, plus, minus, zero, axis, hencky, start_step, start_time, age, status, bin, single_row, lag_lo, lag_hi, rows, even_rows, lag, n_plus, n_minus, n_zero, g, g_dpd, g_even |
| `strain_heat.csv` | pair and stress row of the first 5 tau0 | line, label, group, axis, hencky, step, lag, t_plus, t_minus, t_zero |
| `strain_checks.csv` | pair | line, label, group, axis, hencky, age, frames, s_plus, s_minus, s_zero, largest_plus, largest_minus, largest_zero, largest_at_strain, largest_ring, largest_wraps, wrap_axes, wrapped_motifs, dt_peak_plus, lag_peak_plus, dt_peak_minus, lag_peak_minus |

- `age` is the branch's start time minus the start of the run without strain (the quench of a model run).
- The temperatures are kinetic, V tr(P_kin) / (3N - 3) from each stress row; `dt_peak` is the largest T+- - T0 of the
  first 5 tau0 (T+- - kT without a run without strain).
- `frames`: the last 50 frames of the +E branch after the strain that -E and the run without strain have too. s and
  the size of the largest O-O component are averaged over them, for the check that the strain does not speed up
  ordering (the proposal of 12 Nov 2026, section 5.1).
- At the strain (the branch's first frame): the largest O-O component, whether it is a ring, and the O-O rings that
  wind round the box: their minimum-image steps from sticker to sticker add up to a whole box along `wrap_axes`. A
  winding strand is its own image, the stress it carries is not isotropic, and its pairs are reported apart.
- The pairs' events of the locked endpoint come from `-order-survival` or `-order-endpoints` on the branches and on the
  main runs; the group of a pair (ordered or not at t_w) is decided from them before FILE is written.

**Criteria.** `tools/strain_criteria.py` (numpy) computes the criteria fixed before any strained data (the proposal of
12 Nov 2026, sections 5 and 7) from these tables, with the verdicts of `docs/validation.md`:

    py -3.14 -I tools/strain_criteria.py validate <response dir> <references> [--group G]
    py -3.14 -I tools/strain_criteria.py aging <response dir> --size L [--main 0.05]

- `validate`, in equilibrium against `g_no_dpd` of each replica (the references file lists `label stress_acf.csv`):
  A, the amplitude over the single rows at the smaller E, within [0.98, 1.02]; B, the amplitude over 0.5-16 tau0 at the
  larger E, holding 1 with a half-width of at most 0.15; C, the simultaneous 95 % band of G_step - G_ref over every row
  and bin to 50 tau0 holding 0. The ratio of the two amplitudes and the heat are reported.
- `aging`, per group: s and the largest O-O component of each sign against the run without strain (margins 0.005 and
  0.1 L), b = G_even / G and c = G(0.025) / G(0.05) over 0.5-16 tau0 (margin 0.15).
- On the laptop trial above (one checkpoint, three axes, the reference its own 200 tau0 record) A passed at E = 0.025
  (1.006, [0.999, 1.016]) and showed the stiff terms' 1.4 % at 0.05 (1.018); B and C failed there as they should with
  three axes of one configuration and a reference without its own error: that is no validation.

## Second link: risk set, anchors and resistances

Three commands follow a free pair of motifs on two chains that already share an edge (the anchor) until the pair
links, or not, within a horizon. `-risk-rows` builds the rows, `-risk-fit` fits stratified Poisson models on them, and
`-risk-score` scores locked models on other systems. Each gives the same bytes at any `-threads`.

### -risk-rows

`-risk-rows DIR|FILE` reads the runs in DIR (each subdirectory that holds a traj.mnm, or DIR itself when none does)
or listed in FILE (one directory per line, relative to the file's directory), and writes
`risk_rows.mnm` for each run under `-out`, at the run's path relative to the runs' common parent. With `-risk-npy on`,
the same rows also go to `npy/` as one .npy column per field. `risk_rows_summary.csv` lists each run with its checks.

**Frames.** A frame is in window k when its step lies within round(half / dt) of origin + round(age_k / dt). The
origin is the run's first frame. The defaults are ages 1000, 10000 and 19000 tau0 (`-risk-ages`) and half width 500
(`-risk-half`). Ages, half width and horizon must be whole numbers of steps. Windows may not overlap, and the last
frame of a window plus the horizon must lie inside the run. Each frame's sticker graph must equal the event log
replayed through its step, events of that step included; a frame that differs stops the run.

**Rows.** A frame s gives one row per pair of motifs a < b on two chains that share at least one edge, both of
degree < 2 and not linked to each other. For each row:

| Field | Meaning |
|---|---|
| `hit` | the log links a-b at a step in (s, s + horizon], horizon from `-risk-horizon` (default 2 tau0) |
| `delay` | steps from s to that link, 0 without one |
| `nanc` | edges between the two chains at s |
| `nanc_pre` | edges between them after every event logged before the link (log order); -1 without a hit |
| `stable` | no edge between the two chains is made or broken in (s, link), or in (s, s + horizon] without a hit |
| `dsum`, `lab` | degree of a plus degree of b, and the number of O labels among them, at s; stratum 3 dsum + lab |
| `loop` | an edge inside the chain of a or of b at s |
| `Lraw` | the shortest backbone path from a to b through one anchor, in bonds |
| `R2`, `R` | effective resistances, one per w of `-risk-w` (default 0.75 and 1.3) |

Backbone bonds have conductance 1 and sticker edges conductance w. R is computed on the whole network of the frame.
R2 is computed on the two chains alone: both backbones, the edges between them and the edges inside each. L = Lraw +
1/w is the resistance of the best single path, so Rayleigh's monotonicity gives R <= R2 <= L. With one anchor and no
loop, R2 = L.

**Resistances.** Backbones are Kron-reduced to their sticker beads: consecutive stickers s_i < s_(i+1) of a chain are
joined by conductance 1 / (s_(i+1) - s_i). Each component with two or more queried motifs is factored with its queried
motifs last. The factor is the Grassmann-Taksar-Heyman form of the Cholesky factor of the grounded Laplacian
(O'Cinneide, Numer. Math. 65, 1993). Each pivot is minus the sum of the off-diagonal entries below it, which all have
one sign, so nothing cancels. The rows of U = L_T^(-T) for the queried block then give R = |u_a - u_b|^2. The AVX2
kernels take four rows at a time; the scalar kernels differ from them by rounding only.

**Checks.** Every run reports four checks:
- the frames whose graph differs from the log, which must be none;
- the largest |L - R2| / R2 over rows with one anchor and no loop, which must stay below 1e-9;
- the largest Rayleigh excess, (R - R2) / R2 or (R2 - L) / L, which must stay below 1e-9;
- R2 recomputed on the unreduced bead graph for the first `-risk-reference` chain pairs (default 40), which must
  agree to 1e-8.

A check that fails stops the run.

**Against an independent Python extraction** (the anchor-transfer study: P1, 72 runs; the test systems, 120 runs):
- every integer and boolean column agrees on all 31,131,954 and 96,475,384 rows;
- R2 agrees to 6.9e-14 and 4.0e-13;
- R agrees with a long-double recomputation of the same factor to 4.3e-15 and 5.3e-15. Python's own R is off that
  reference by up to 3.6e-12 and 1.4e-11, so R is checked against the long-double reference, not against Python.

The reference counts of the Python extraction at w = 0.75 and R >= 10 come out exactly: 7,255,835 / 6,696,285 / 6,102,779 rows and 20,435 /
19,163 / 17,803 events. Times: 40 s for P1 and 1 min 44 s for the test systems on 6 threads. The Python extraction
took 56 min on 6 processes for P1.

**Shortest path D2 (`-risk-d2 on`, post hoc).** D2 is the shortest path from a to b on the same two-chain graph as
R2, each backbone bond of length 1 and each sticker edge, between the chains or inside either, of length 1/w. The
lengths are the resistances of R2's network, so R2 <= D2 <= L: one path never conducts better than the whole network,
and the path through the best single anchor is one of the paths. With one anchor and no loop the graph is a tree and
D2 = L. A path may cross between the chains more than once, so D2 < L can also occur with two anchors and no loop.
Comparing L with R2 changes two things at once, the length of the shortest path and the share of the parallel paths;
D2 changes only the first.

`graph::TwoChainPath` builds the graph from the sticker beads and the frame's edges itself, not from the reduced
edges of R2, and runs a dense Dijkstra from each motif of the lower chain (a few tens of nodes per pair). The option
needs `-risk-npy on`: D2 goes to the npy columns `D2_<w>` only, and `risk_rows.mnm` stays as it was, byte for byte.
Three more checks stop the run when they fail:
- the largest |L - D2| / L over rows with one anchor and no loop, below 1e-9;
- the largest (R2 - D2) / D2 or (D2 - L) / L, below 1e-9;
- D2 recomputed for the first `-risk-reference` chain pairs by `graph::BeadTwoChainPath`, a heap Dijkstra on the
  unreduced bead graph of the two chains, to 1e-8; at least one row must be checked.

The console adds one line per run with these checks and the number of rows with D2 < L at the last w.

On the 192 production runs of the anchor-transfer study, with `-risk-d2 on -risk-npy on -threads 8`:
- every risk_rows.mnm (192 runs) and every npy column they share are identical to the rows checked above;
- D2 = L on the tree rows to 2.2e-16; R2 <= D2 <= L to 1.8e-15 relative;
- D2 against the bead graph to 2.2e-16 on 218,232 row-w pairs;
- times 44 s (P1) and 1 min 43 s (test systems).

`-risk-fit` and `-risk-score` read risk_rows.mnm, so they do not see D2. The post hoc D2 models (ln D2, ln D2 + ln
R2) were fitted and scored from the npy columns with the study's Python analysis code, which reproduces the
D2 comparison reported in the study to every printed digit.

### -risk-fit

`-risk-fit DIR|FILE` reads rows files: every `risk_rows.mnm` below DIR, sorted, or the files FILE lists. All files
must share their windows and w. For each w and window it keeps the rows with R(w) >= `-risk-rmin` (default 10) and
fits each model of `-risk-models` (default M0,ML,MR2,ML+R2,MR):

    log mu_i = alpha_k(i) + beta . x_i,    x from ln L, ln R2, ln R at that w,  k = 3 dsum + lab (9 strata)

M0 has strata only. ML adds ln L, MR2 adds ln R2, ML+R2 adds both, and MR adds ln R.

The fit maximises the Poisson likelihood with the intercepts profiled out. For a given beta, alpha_k = ln(Y_k /
S_k(beta)), where Y_k is the number of events and S_k = sum over stratum k of exp(beta . x). Newton starts from beta
= 0 and uses the exact gradient and Hessian. It stops after the first step with max |step| < 1e-9; alpha and the
log-likelihood l = sum (y ln mu - mu) are then evaluated at the final beta. Covariates are centred on their stratum
mean before the sums. This leaves l unchanged and keeps the stratum covariances from cancelling. Each sum is a
block_reduce: blocks of 4096 rows, each summed in row order, then combined pairwise in a fixed tree, so the result
does not depend on the thread count. A stratum without events gets alpha = -inf (null in JSON); a cell without any
event gets beta = NaN.

`coef.json` in `-out`, with its SHA-256 in `coef.json.sha256`, holds:
- each rows file with its hash, the totals and the checks;
- `fits[w][age]` with rows, events, rows and events per stratum, the Lraw range, and for each model its terms,
  alpha, beta, log-likelihood, Newton steps and in-sample gain over M0 per event.

The `fits` layout is that of the lock's `coef_P1.json`, so `-risk-score` reads either.

**Against `coef_P1.json`** (P1, 72 files; 6 s on 6 threads, the same bytes on 1, 3 and 6):
- counts, strata and Lraw ranges are equal;
- log-likelihoods agree to 1.7e-15 relative and beta to 8.1e-10;
- alpha agrees to 1.9e-9 absolute, which is 5.4e-7 relative where alpha = 0.0018.

At the exact maximum (every sum exactly rounded, one more Newton step), the fit here is within 6.3e-13 of beta and
1.1e-13 of alpha. `coef_P1.json` is up to 8.1e-10 from beta and 1.9e-9 from alpha: its uncentred gradient leaves
Newton at rounding noise near 1e-10. The gate is therefore set as follows:
- beta and l agree with `coef_P1.json` to 1e-9 relative;
- alpha and beta lie within 1e-9 of the exact maximum.

A 1e-9 relative gate on alpha against the Python file cannot hold for an alpha near zero.

### -risk-score

`-risk-score DIR -risk-coef FILE` scores the locked models of FILE (`coef.json`, or a file of its layout) on the
systems in DIR. Each subdirectory of DIR is a system, and its rows files, sorted, are the replicas. FILE's SHA-256
must match `FILE.sha256`, or the file with FILE's extension replaced by `.sha256` (first field), or nothing runs.
Every system must have the same number of replicas: the bootstrap draws one set of resamples for all of them.

**Domain.** At each w of the lock, rows with R(w) >= `-risk-rmin` whose stratum has a locked M0 intercept are
counted. They are main when Lraw <= the lock's Lraw_max at that age, and extrapolation otherwise. Rows of a stratum
without an intercept are counted apart. The main rows split into three groups:
- one anchor without a loop;
- one anchor with a loop;
- two anchors or more.

The stable rows are the main rows with `stable`.

**Per replica**, in row order, for each subset:
- rows and events O;
- E = sum mu and l = sum y eta - sum mu for each model (eta is the locked linear predictor);
- events and E of ML per age.

The main and stable rows of each replica also fill bins of eta_ML: width 0.002 from -30, 17,500 bins (an eta outside
them stops the run). Point estimates use the sums over replicas. A bootstrap resample b weights replica r by the number
of times it was drawn, W[b][r], so its sums are W @ (per-replica sums).

**Statistics.** For each system and w:
- O/E of ML.
- The calibration slope b of y ~ exp(a + b eta_ML), one a and one b over the ages. Newton runs from b = 1 to a step
  below 1e-12. The point estimate is computed on the rows; each resample's slope is computed on its bins, with the
  bin mean standing for eta.
- Gains per event, (l_i - l_j) / O.
- Intervals: the 2.5 % and 97.5 % quantiles (type 7, numpy's default) of the resamples.

The resample slopes run in parallel, one per task, so the order of tasks does not matter.

| Part | Contents |
|---|---|
| `T1` | main rows: O/E and its interval, b (rows), b on bins, the interval of b, gain ML - M0 and its interval, O/E and events per age, and the decision |
| `T2` | each group: gains MR2 - ML, ML+R2 - ML, MR2 - MR, ML - M0 with intervals and verdicts, O/E of ML; `all_main`: the first three gains on all main rows |
| `T3` | events by anchors at s and just before the link ("nanc->nanc_pre"); T1 on the stable rows |
| `extrap` | rows, events, O/E and gain ML - M0 with intervals |
| `refit_beta` | beta of ML, MR2, MR and ML+R2 re-fitted on each age's main rows (description only), and the locked beta of ML |
| `by_stratum`, `by_Lraw`, `by_Lraw_extrap` | rows, O and E of ML per stratum, and per Lraw bin [0, 10, 14, 18, 22, 26, 30, 36, 43, 50, 60, 80, 200) with rows |

The T1 decision:
- PASS: the O/E interval lies inside its band, the b interval inside its band, and the gain interval above 0. The
  bands come from `-risk-bands`, default 0.8:1.25 for O/E and 0.8:1.2 for b.
- FAIL: the O/E or the b interval lies wholly outside its band.
- INCONCLUSIVE: otherwise.

A T2 verdict is "INCONCLUSIVE (fewer than N events)" below N = `-risk-min-events` events (default 300). Otherwise it
is "positive" (interval above 0), "negative" (interval below 0) or "not separated from 0" (interval contains 0).

With `-risk-claim W:SYSTEM`, `transfer_claim` lists the T1 decisions at w W. The claim is supported when every system
passes. SYSTEM is the replicate system: if it does not pass, the others are read as description only.

**Resamples.** `-boot-indices FILE.npy` gives the resamples as a matrix of replica indices, one row per resample.
This is how the lock's numpy draws are reproduced:

    numpy.random.default_rng(20261203).integers(0, 40, (2000, 40))

Without it, `-boot N` resamples are drawn with Philox4x32-10 (`rng/philox.hpp`) from `-seed`:
- resample b reads blocks at counters (i, b, 0, 0) under the key philox_key(seed, "BOO1");
- each 32-bit word becomes an index by Lemire's method, skipping the words whose low product falls below
  2^32 mod replicas.

`score.json`, with `score.json.sha256`, records the lock's hash, the resamples (file and hash, or seed and
generator), the settings, the replicas, `by_w[w][system]` and the claim.

**Against the lock's `anchor_score.py`** (numpy indices; 16.5 s on 6 threads, the same bytes on 1 thread):
- on the test systems, all 1,288 numbers of `ket_qua_neo.json` agree to 4.1e-10 relative, and every decision,
  verdict and the claim is identical;
- on the dry run with P1 renamed as test systems, all 1,193 numbers of `dryrun_result.json` agree to 6.1e-10, with
  identical decisions.

The largest differences are in `refit_beta`, where Python's Newton stops at its rounding noise (see -risk-fit).

With Philox resamples, all 54 T1 decisions, the T3 decisions and the claim match numpy's for each of nine seeds
(20261203 and 1 to 8). Three T2 verdicts at w = 1.3 change with the seed:
- s14, multi, ML+R2 - ML, in 4 of 9 seeds. Its lower bound scatters from -0.0016 to +0.0011, and numpy's draw gives
  +0.0008.
- s14, multi, MR2 - MR, in 2 of 9.
- c8, one anchor without a loop, MR2 - ML, in 1 of 9.

These intervals sit on 0 within the Monte Carlo error of 2000 resamples.

## Not yet

D2 in the rows file and as a model of `-risk-fit` and `-risk-score` (MD2, MD2+R2): only when a lock asks for it.

Other rows of the plan's table:
- orientational correlation against distance;
- network descriptors of the sticker graph: cycle rank, percolation, Laplacian spectrum;
- self-scattering.

## Tests

`tests/test_analysis.cpp`:
- The largest eigenvalue of a rotated diagonal matrix is recovered, and the isotropic baseline is exactly 2/3
  at n = 1 and falls with n.
- MSD: one chain moving and one at rest give exactly (Δ/2)² k² after the drift is taken out.
- Bond survival and memory follow a hand-written log with censoring and rebinding. A log that cannot apply to
  its graph is refused.
- A straight four-motif ladder with one end blocked by a D motif, the same ladder bent by 90 degrees
  (straightness 1/2), and a three-motif ring.
- Overlap: three chains scattered across the boundary of a box of 6 and moved by up to 1.5 per coordinate, some
  beads by a whole box, against a direct count over all pairs with the minimum image of unwrapped positions:
  the same counts (93 pairs, 16 of them in the dense window), the pair MSD to 1e-12, and the same rows on 1 and
  3 threads. Comparisons come only at the given lags from each age.
- τ_c of stretched exponentials with β = 0.2, 0.5, 1 and 1.7 is recovered to 1e-9; the statuses and the linear
  fallback.
- Free slots: a four-motif graph overall and per window, by hand. The windows that the density profile hands
  out hold exactly the beads its window densities count.
- `-analyze` writes every table for a short run.

`tests/test_order_events.cpp`:
- An aligned stack of eight motifs is one cluster (λ 2/3, its three bonds), whose null is itself. A motif turned
  end over end stays in it; one tilted by 45 degrees splits it, one tilted by 25 degrees does not; a D motif
  splits it; 1.6 σ apart there is no contact. A tilted box is refused.
- A ring of motifs around a box of 6 (the cell list) and of 4 (every pair) wraps along x, with unwrapped
  positions too; the same motifs without two of them cross the boundary without wrapping.
- Random stickers and directions, shifted by whole boxes, at 30 and 60 degrees, with 60 motifs in a box of 6 and
  400 in a box of 15: the same clusters, λ to 1e-12 and chains as a direct search over every pair. The null is
  the same twice.
- The null is unbiased: over 400 configurations of random directions, the observed largest cluster minus the
  null's mean is −0.21 ± 0.44 (observed mean 29.9).
- A stack along z among isolated motifs along x: the null's 99 % size stays below the stack.
- Order events by hand: turnover of one member per frame persists, exactly half kept persists, a quarter kept
  does not (censored at t_end − Δt_persist), a frame below Q_c restarts the window, frames before the quench are
  left out, two merging windows keep the older start, a run shorter than Δt_persist gets a negative time.
- Kaplan-Meier, the restricted mean and S(t) against a hand calculation with ties between events and a
  censoring; bootstrap intervals that repeat with the seed, and collapse when every run has its event; Wilson
  intervals for 0, 4 and 8 of 8.
- The survey of a control lists every window, the one a frame below Q_c cuts and the one still open.
- The threshold rule on three hand-made control runs: n_c = 4 from 303 frames, Δt_persist = 30 from three windows,
  one false alarm in three at T_obs = 70 and none at 40, the least Δt_persist for 5 % (31 or 40 with frame
  intervals of 1 or 10), a run shorter than Δt_persist left out.
- `-order-survival` over a directory of three runs and over a list of two; `-order-thresholds` over the same runs,
  whose thresholds.in `-a` reads back for `-order-survival`; `-analyze` writes order_event.csv only with
  `-order-size`.

`tests/test_endpoints.cpp`:
- O-O components by hand: a path, a ring, a pair, an O motif bonded only to a D motif, and a D-D edge, with
  members, edges, rings and chains. With every direction +z, P̄2 is 1 and so is the null, and the strict test fails;
  a perpendicular motif gives −1/2; without shuffles nothing passes. A D motif opens a pair. A third partner, and a
  graph of another size, are refused.
- On random valence-2 graphs with ten rings closed by hand (20 rings survive in all), the components by size, rings
  apart, are the ladders and rings that order_of_frame walks.
- P̄2 and its null against a recomputation written apart, over deal() for 20 shuffles, to the last bit, with random
  directions and with the largest component turned to +z (then above its null). A deal is a permutation, the
  same for the same seed and shuffle.
- Windows by hand: a component grows, shrinks keeping 4 of 6, breaks into halves (the first listed goes on, the
  other opens a window), merges back (the younger window is dropped), and keeps 2 of 8 (the window ends). The
  owners of each frame, the ids, and the events read off the windows at Δt 30, 60 and 0.
- The events read off one tracker without a limit equal, field by field, those of a tracker with each Δt (0, 10,
  20, 35, 50, 100 and 1e9) over 200 random histories of drifting, merging and vanishing components: 1197 events in
  1400 comparisons.
- Outcomes by hand: T_order, confirmation, birth, follow-up, the first fall below L/2, E(L, 2Δt), the censoring time,
  a run too short.
- s̄ over 5-frame windows, uneven frames refused; the groups at their margins; the four criteria and the choice on
  four runs by four endpoints; specificity at 1 and 2 events in 20; criteria without runs not met.
- The scan of a ladder that grows along +z among random singlets: the frame records, the windows at L 4 and 8 and
  their births, the frames before a quench left out, sizes and shuffles refused.
- `-order-endpoints` over three model and two control runs (the four tables and their rows), a run listed twice
  refused; `-order-survival` and `-analyze` with `-order-object component`; the option checks.

`tests/test_strain.cpp` (step strain, with the run-side checks listed in `docs/stress.md`):
- The bins: rows before 0.5 tau0 one by one, octaves after, lags that round just below an edge.
- Synthetic branches N+- = N0 -+ 3 G E + c E^2 with a drifting N0 and rows missing in -E and in the run without strain:
  G, G_dpd and the even part -c E / 3 to 4e-15, from the rows that are shared.
- The bootstrap over labels: four replicas of two pairs, the mean over pairs, the interval within the replicas' range,
  the se of their mean to 0.03, no spread where they agree, the same draws for one seed.
- Ring winding: a ring through the boundary winds once along x, a unit square and a path do not.
- `-strain-response` on two pairs of branches along x and y from a parent's checkpoint that went on, and a third pair
  that never ran: the curves `test` and `test/A`, the even part, 11 bins and 11 heat rows per pair, 2 frames checked
  against the parent, and the pair left out with its reason.

`tests/test_endpoint_operating.cpp` (rule v3):
- Sustained falls by hand, with K = 5. A stretch of K frames counts and one of K - 1 does not; a stretch that ends the
  run counts; one frame counts only with K = 1; frames up to the confirmation are left out. The median of K frames,
  including an even split for even K, is checked both ways.
- window_frames equals the frames of the s̄ window.
- Operating dg0 on hand-made runs:
  - (a) counts followed events only: every run has an event, one is followed, and the dg0 is not operating;
  - d* stops where a lower dg0 fails, even if a higher one passes;
  - a fall at the lowest dg0 leaves no d*;
  - the side counts (one frame, K 20, K 100, the median).
- The choice takes the endpoint first, then its d*, and ignores criterion 4 of rule v2.
- `-order-endpoints` with and without `-order-operating`: no v3 table without it; with it, the three tables and the
  operating runs counted as model runs. A run in two lists is refused, and the option is refused outside
  `-order-endpoints`.

`tests/test_slab.cpp`:
- The circular centre of a slab across the periodic boundary, with beads moved by whole box edges and an even
  background, is 0 to 1e-9, with the resultant of a uniform slab.
- A synthetic step slab: window densities, sticker and O columns, every bin and the equimolar thickness come
  out exactly; a frame in another box and windows that overlap are refused.
- A smooth tanh slab of 133 thousand beads: thickness 16.005 for 16, fit u_0 = 8.0007 and d = 1.511 for 8
  and 1.5. An evenly filled box gets neither. The slab start of the pilot system has dense 0.85, the block's
  edge as its equimolar thickness, and no fit.
- A slab run through `-run` and `-analyze`: the profile holds the 1024 beads and 128 stickers (to 1e-6, the
  CSV's ten digits), and the dilute window is empty at step 0.

`tests/test_risk.cpp` (second link):
- Frame windows by whole steps; a step written twice keeps its first frame. Refused:
  - an age that is not a whole number of steps;
  - windows that overlap;
  - a window with no room for the horizon;
  - an empty window;
  - a zero horizon;
  - steps going back.
- Rows of three chains by hand:
  - the conditions: 23 rows, sorted, none with a motif of degree 2, a linked pair or two chains without an edge;
  - nanc, dsum and loop;
  - Lraw = 14 through the better anchor;
  - for 3-11: Lraw = 42, R = 14 + 63/16 + 1 + 21 and R2 = Lraw + 1/w = 43 (one anchor, no loop).
- D2 by hand on two of those chains, at w = 1 and 2:
  - one anchor 1-5 and nothing else: D2 = L (29 for 3-7, 15 for 0-4);
  - with the edge 5-7 inside chain 1: 14 + 2/w for 3-7, 14 + 1/w + 7 for 3-6 (the backbone beats the loop), 7 + 2/w
    for 0-7;
  - every pair of the two chains equal on the bead graph.
- The hit window includes s + horizon and not s. nanc_pre counts a third anchor made before the link, and stable
  rows are marked.
- nanc_pre after an anchor breaks, and after a link made and broken in one step. At a frame of that step, both events
  are already in the graph.
- The event log replay against frames: missing and extra edges are counted, and a link that came and went between
  frames is not. Refused:
  - steps going back;
  - a motif out of range;
  - a third partner;
  - breaking an edge that is not there;
  - the same edge twice.

  A second partner is accepted.
- The rows file round trip, bit for bit; a damaged byte is refused; the .npy columns are checked.
- `-risk-rows` on two short runs:
  - the same bytes on 1 and 3 threads;
  - one run alone writes the same rows;
  - scalar kernels agree to 1e-13.
- On those rows:
  - `-risk-fit` writes the same coef.json on 1 and 3 threads;
  - `-risk-score` of two systems, with Philox resamples, writes the same score.json on 1 and 3 threads;
  - a hash that does not match stops the score.

`tests/test_stats.cpp`:
- SHA-256: the FIPS 180-4 examples, a million 'a' fed in uneven pieces, and the hash file check in both forms.
- JSON:
  - round trip of strings, integers, shortest doubles, -0.0, NaN as null and arrays;
  - Python's NaN and -Infinity read;
  - a trailing comma refused.
- .npy integers of '<i8' (2-D) and '<i4' read back; '<f8' refused.
- Bootstrap indices from Philox: in range, the same for one seed and different for another, chi-square 33.8 on 39
  degrees of freedom over 2000 x 40 draws.
- block_reduce: the same bits on 1, 3 and 8 threads, and the sum to 1e-9 of a long-double sum.
- The stratified Poisson fit on rows with exactly multiplicative rates:
  - beta = ln 2 and ln 3, and alpha the log base rates, to 1e-12;
  - the log-likelihood by hand;
  - a stratum without events gets -inf;
  - the same bits on 1 and 8 threads;
  - M0 gives ln(Y / N);
  - no event at all gives NaN.
- The calibration slope of two values of eta, on rows and on bins, equals their log rate ratio over their distance
  to 1e-12 (the same bits on 1 and 3 threads).
- The type-7 quantile against numpy: 1.75 and 2.5 of {1, 2, 3, 4}, and positions 49.975 and 1949.025 of 2000 values.

`tests/test_stress.cpp`: G(t) of a made-up series against brute-force sums (the 1/5 and 2/30 weights, an
isotropic part that cancels, the part without DPD, the centred variant, the trapezoid integral, the lag grid),
2e-14; a run without frames gets stress_acf.csv alone. By hand: G(t) of a 512-bead melt against numpy, 4e-10.
