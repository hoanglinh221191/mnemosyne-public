# Validation: tests T4-T6 and the time step

`mnemo -validate t4,t5,t6,dt|all -out DIR -threads N` runs the tests T4-T6 of the study plan (plan v02, section 6)
and its time-step test (section 13). It computes reference integrals, runs replicas through the same `run_md` as `-run`
(N at a time, each on one thread), and writes `DIR/report.md` with a verdict per criterion, the tables as CSV
and `DIR/validate.log`.

    mnemo -validate all -out validation -threads 14
    mnemo -validate t5 -validate-scale 0 -out refs          # the references alone, about a minute
    mnemo -validate all -validate-scale 0.01 -out smoke     # the whole machinery on 1 % of the lengths

- An interrupted validation continues where it stopped when started again with the same options: finished
  runs are kept, the others go on from their checkpoints. The run lengths depend on `-validate-scale`, so a
  directory refuses another scale.
- The validation holds `DIR/mnemo.lock`; a lock left inside one of its runs by an interrupted validation is
  stale and is removed. The lock of `DIR` itself, left by a validation that was killed, must be removed by hand
  once no validation runs there.
- `-attraction` and `-attraction-cutoff` reach every run and so every reference Hamiltonian (model v03). The
  directory keeps them in `validate_attraction.txt` and refuses another value; a directory from before that stamp
  holds runs without the attraction.
- `-simd` reaches every run too (`-simd avx2` keeps an untested kernel out). The other options of T4-T6 are the
  tests' own; the time-step test runs the model of the command line (below).
- `-validate-seed K` moves every seed by 1000000 K, those of the runs and those of the reference pools and
  batches, for an independent repeat. The directory keeps K in `validate_seed.txt` (a directory from before that
  stamp has K = 0) and refuses another one; K = 0 gives the seeds of the earlier versions.
- `-validate-confirm DIR` makes the validation the repeat of the finished one in DIR, which must have another K
  and the same scale and attraction (Repeats, below).
- Exit code 0 when nothing failed; 1 when a job or an analysis failed or a FAIL is confirmed; 2 when FAILs wait
  for their repeat.

**At λ = 0.65 (model v03).** The test parameters were set for λ = 0. T4 keeps its meaning with them: the
attraction holds the two molecules together, so P(bound) rises from 0.13-0.33 to 0.79-0.92. At a tenth of the
length every case passed or was inconclusive, the deviations of P(bound) at most 0.8 %; at 1 % they read 1-9 %
low, the trace of the gas start (5 tau0 of burn-in against strong binding). T5 and T6 do not keep theirs: K2 grows
from 53 to 1249 sigma^3 and K from 152 to 9200, so K c is about 8 at the lowest concentration and the ladders are
far from the dilute limit the extrapolation needs. They test the many-body sticker terms, which the attraction
does not touch, so they stay at λ = 0; at λ = 0.65 they would need their eps retuned first. T4 and the time step at
λ = 0.65 cost about 6 core-hours (a time-step replica about 20 min on one core).

## What the references rest on

The Hamiltonian is written a second time in `src/validate/reference_energy.cpp`, term by term from the formulas
stated in `forces/params.hpp` and `stickers/params.hpp`, without the force field or the sticker terms. Unit
tests compare the two on three linked molecules in all eight motif-state combinations, and on open ladders and
rings of four and five molecules in all their combinations, with the attraction off and on (they agree to
4e-15).

The molecules of T4-T6 carry one motif of 4 beads and nothing else: the production motif, its sticker on the
third bead. Their conformations come from Metropolis Monte Carlo of one isolated molecule (single-bead moves,
step tuned in the burn-in and then fixed), each turned by a uniformly random rotation (Shoemake). A unit test
checks the sampler against a quadrature of a three-bead chain.

## Intervals and verdicts

Every estimate is a function of the column means of "unit" tables, and the units must be independent:

- runs: one unit per replica, its average over the analysed window. Replicas are independent by construction
  (each has its own seed and start); blocks of one run are not, however long. In the runs of 31 Oct 2026 the
  standard error from 20 blocks per replica agreed with the one between replicas on average (a geometric mean of
  the ratio of 1.03 over 50 counts of T5 and T6) but scattered by about 30 % from quantity to quantity. The
  reports keep that ratio as the column SE blocks / replicas, a diagnostic that no verdict uses.
- references: one unit per batch, and every batch samples its own pool of conformations along with its own
  integrals. With one pool shared by all batches the intervals left out the pool's error: over 12 pool seeds the
  T5 straightness of 4-ladders scattered 1.2 times, and ln J_4 1.5 times, as widely as the batches said.

Intervals are the delete-one-unit jackknife with Student's t: within each table the units are left out one at a
time, the variances of the independent tables add, and the degrees of freedom are Welch-Satterthwaite's (n - 1
for one table). For a mean this is the classical interval of s / sqrt(n).

Verdicts against a reference, which is exact up to its statistical error:
- FAIL when the interval of the deviation lies wholly outside the tolerance, at any width;
- underpowered when its half-width exceeds the tolerance: the run cannot decide the criterion, which is reported,
  not judged;
- otherwise FAIL when it excludes 0, pass when it holds 0.

Equivalence (the time step: two one-sided tests on the 90 % interval) is FAIL when the interval lies wholly
outside the margin, underpowered when its half-width exceeds the margin, pass when it lies inside, inconclusive
otherwise.

**Repeats.** T4-T6 judge about 25 criteria at 95 %. With a correct code about one false FAIL is expected per
validation, and none at all only about 30 % of the time. So a FAIL counts only when it repeats: the report marks
every FAIL unconfirmed, and a second validation with another `-validate-seed` and `-validate-confirm` naming the
first confirms the FAILs that fail again. A FAIL in only one of the two stays unconfirmed. Each validation keeps
its own verdicts in `verdicts.csv`.

    mnemo -validate all -out validation_k0 -threads 48
    mnemo -validate all -validate-seed 1 -validate-confirm validation_k0 -out validation_k1 -threads 48

The validation of 31 Oct 2026 shows why: its FAILs came from a reference computed once with fixed seeds (the T5
straightness of 4-ladders: seed 41 gave 0.8634, 11 other seeds 0.8674 with a spread of 0.0020, MD 0.8675), from a
2.7-sigma count at the lowest concentration, and from random numbers alone (the time step's s over [0, 10] tau0,
below). A repeat on another machine with the same seeds repeated the references and the switch clocks bit for
bit.

## T4: two free motifs

Two molecules in a periodic box of edge 8 sigma. With s the sticker separation (minimum image) and the average
over the two molecules' conformations and orientations, exactly in the box:

    P(bound) / P(free) = J2 / (V - B)
    J2    = integral over |s| < R_link of < exp(-(U_edge + U_wca,ab) / kT) >
    V - B = integral over the box      of < exp(-U_wca,ab / kT) >

Both are Monte Carlo integrals (s uniform in the ball, respectively the box). Cases:

| case | what it checks |
|---|---|
| t4a | D-D link (A = 1), eps_dd 7.5 |
| t4b | O-O link with A_OO, eps_oo 10.5 |
| t4c | D <-> O switching too: the eight states (z_a, z_b, edge) |
| t4b_dpd | t4b with the DPD thermostat |
| t4b_dt0.01, t4b_dt0.0025 | t4b at other time steps |

With switching a state weighs Omega(z_a) Omega(z_b) exp(-dg0 (z_a + z_b) / kT) times J2(z_a, z_b) or
(V - B)(z_a, z_b), where Omega(O) / Omega(D) = exp(-beta (F_O - F_D)) is the bending free energy of raising the
motif's constant from kappa_d to kappa_o, by Bennett's acceptance ratio over 12 constants evenly spaced in
ln(kappa + 1).

Pass: the 95 % interval of the relative deviation (MD / reference - 1) holds 0 and is within +-2 %. The six
classes of t4c (free and bound D-D, D-O, O-O) use Bonferroni intervals over six and +-5 %. The time step:
P(bound) of t4b at 0.005 against 0.0025, 90 % interval within +-5 %; the t4b_dt rows give each time step's
deviation from the exact answer. Each case has 8 replicas. Without the attraction P(bound) is 0.2-0.5 and
fluctuates enough that most intervals are 3-5 % wide, so most T4 criteria come out underpowered there; at
lambda = 0.65 (P(bound) 0.8-0.9) they are 0.5-1.1 % wide and judged.

## T5: the Oosawa limit, and T6: the control architecture

256 molecules, every motif O, no switching, from the gas start, at three concentrations (T5) or two (T6). Ladders
are the connected parts of the sticker graph: open paths and rings, since no motif has more than two partners.
For an ideal mixture of ladders the law of mass action gives

    c_n      = (J_n / 2) c_1^n          open ladders, n >= 2   (n! / 2 labelled paths over n! permutations)
    c_n^ring = (J_n^ring / 2n) c_1^n    rings, n >= 3          ((n - 1)! / 2 labelled cycles)

with J_n the integral over the positions, orientations and conformations of molecules 2..n relative to molecule
1 of exp(-H / kT) of the path 1-2-...-n: its edges, U_3 at its inner motifs, WCA (with the attraction when
`-attraction` is on) between every pair of molecules. J_n and J_n^ring come from Rosenbluth chain growth: each
added molecule gets 256 candidates with the sticker uniform in the ball of R_link around the last sticker, one is
kept with probability proportional to its Boltzmann weight, and the chain weight gathers the ball volume times
the mean candidate weight, an unbiased estimate of J_n at every length; closing each chain gives the ring weight.
64 batches of 2000 chains, each batch with its own pool of 20000 conformations. A unit test checks the growth
against the exact factorisation J_n = J2^(n-1) q^(n-2) without excluded volume. The Oosawa form
c_n = K2 K^(n-2) c_1^n has K2 = J2 / 2 and K = J3 / J2; the report gives J_n / (J2 K^(n-2)), how far the exact
integrals are from it.

From the event log, exact to the step: R_n = <N_n> V^(n-1) / <N_1>^n at each concentration. A straight line of
ln R_n against the concentration, extrapolated to zero, is compared with ln(J_n / 2) (rings: ln(J_n^ring / 2n));
its slope is the excluded volume between ladders, the deviation at finite concentration. Pass for n = 2..5 and
for rings of 3 where the reference knows them to +-10 %: the 95 % interval of (intercept - ideal) holds 0 and is
within +-0.1. From frames every 50 tau0: the straightness -e_prev . e_next of the inner motifs of open ladders of
3 and 4 against the reference's (pass: interval holds 0, within +-0.03).

Replicas: 32, 16 and 8 at c0, 2 c0 and 4 c0 (T5); 32 and 16 at c0 and 2 c0 (T6). The line gives the intercept the
weights 1, 1/2 and -1/2 (T5), 2 and -1 (T6), and the counts fluctuate most at c0, where long ladders are rarest,
so c0 decides the interval. With 8 replicas at every concentration the expected 95 % half-widths, from the spread
between the replicas of 31 Oct 2026, were about 0.15 for ln R_4 of T5 and 0.12-0.17 for ln R_3 of T6, beyond the
tolerance; this allocation brings them to about 0.07, 0.7 of the tolerance, so that a correct code passes most of
the time. ln R_5 stays near 0.14 and comes out underpowered.

T6 sets kappa_s = eps3 = 0 and a0 = 1 (A_OO = 1): valence 2 in the same topology space, without order. Its open
ladders must be less straight than those of T5 (the 95 % interval of the difference below 0). At these
parameters most of its trimers are rings.

## The time step in the dense system

The test runs the model of the command line: its system, force field with the attraction, stickers, thermostat
and dt, for example `mnemo -validate dt -a arg/system.in -out DIR` with the system file of a production package.
The test sets only its protocol: 16 replicas, a melt of 300 tau0 without stickers from the lattice start, then the
stickers switched on (the quench) for 200 tau0 at dt and again at dt / 2, from the same checkpoint and seed. The
directory keeps the model in `validate_dt.txt` and refuses another; time-step runs made before that stamp ran the
code's defaults (128 chains of 32 beads at density 0.85, DPD, kappa_d = kappa_o = 0) with the directory's
attraction.

With those defaults a D -> O switch always costs dg0 (no bending term, eps_dd = eps_do), so its acceptance does
not depend on the configuration and s early after the quench is a property of the random numbers alone: in the
runs of 31 Oct 2026 s over [0, 10] tau0 came out the same to the last digit on two machines and at two lambdas,
and the switch clocks alone reproduce it. Test the model with its own bending constants.

Observables of each branch:

- averages over the windows [0, 10], [10, 50] and [50, 200] tau0 after the quench: T, potential and sticker
  energy per bead, edges and O-O edges per motif, s;
- link, unlink, D -> O and O -> D rates per motif and tau0;
- the restricted mean bond lifetime to 50 tau0 (area under the Kaplan-Meier survival);
- bead and chain MSD from the quench at 1, 10 and 100 tau0;
- stress (rows every 0.05 tau0 in both branches, `docs/stress.md`): the mean pressure in each window, and over
  [50, 200] tau0 the stress relaxation G(0) without the DPD part and the integral of G to 1 tau0 with and without
  it. G here correlates the deviations from the window's means: the branches age after the quench, and the melt
  keeps a little of the lattice start's alignment, whose square would otherwise dominate (in a 1 % smoke run
  G(0) was 10^4 instead of about 55). It is a paired observable, not the G(t) of a stationary liquid.

Pass when the 90 % paired t interval of the relative change (dt against dt / 2) lies within +-5 % (two one-sided
tests), fail when it lies wholly outside, underpowered when it is wider than the margin, inconclusive otherwise.
Windows with few switch events (s over [0, 10] tau0: about 6 per replica) are underpowered.

Branch runs made before stress output existed cannot be continued with the new options (`-stress-every`
differs): remove their directories (`runs/dt/r*/dt0.005`, `dt0.0025`) to run them again; the melts are reused.
A branch without stress.mnm gives n/a for the stress rows.

## Cost

References: about 80 s on 8 threads. Runs at full scale, estimated from single-run timings on the development
laptop (about 280 ns per bead and step for the dilute systems, 6 us per step for the two-molecule boxes):
T5 and T6 about 46 core-hours (104 replicas of 1024 beads, 5.5e6 steps), T4 about 2, the time step about 1 at
the defaults (5-6 with the attraction). A repeat with another `-validate-seed` costs the same again.
`validate.log` records every job's time.
