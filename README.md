# MNEMOSYNE

Reactive bead-spring molecular dynamics for the study of condensate aging: Kremer-Grest chains whose motifs switch
between a disordered state D and an ordered state O and bind through stickers of valence two. Mnemosyne is the
Titaness of memory; the code exists to measure how the memory of topology and stress shapes condensate aging.

Version 0.3.0 contains:
- the backbone force field (WCA, FENE and bending, and a non-specific Lennard-Jones attraction that is off by
  default) with scalar, AVX, AVX2 and AVX-512 kernels chosen at run time;
- the sticker layer (valence-2 graph on motifs, D <-> O switches, A_OO and U_3) with its reaction step;
- the BAOAB integrator with the DPD pair thermostat (or a Langevin control, or none), on a thread executor whose
  results do not depend on the thread count;
- output streams of CRC-checked records, with checkpoints that continue a run bit for bit; lattice, gas, slab and
  droplet starts;
- interventions on a running system: a friction in one layer, runs in which no bond can form, and rules on which
  pairs of motifs may bond;
- the analysis of MSD, bond memory, O ladders, Q, order events, O-O components and the density profile;
- the stress tensor (every term, the DPD momentum flux), G(t) of a stationary stretch and step strain;
- the second-link analysis: risk rows with effective resistances and shortest paths on the sticker network,
  stratified Poisson fits, and the scoring of locked models on new systems;
- unit tests (T1-T3) and `-validate`, which checks the dynamics against reference integrals of the same
  Hamiltonian (T4-T6) and against a halved time step.

## Build

Needs a C++23 compiler (clang++ by default; g++ also works) and GNU make. Only the C++ standard library is used.

    mingw32-make BUILD_DIR=build -j8 all     # Windows, MSYS2 UCRT64 (put C:/msys64/ucrt64/bin first in PATH)
    mingw32-make BUILD_DIR=build check       # run the tests
    make -j8 all && make check               # Linux

The binary is `BUILD_DIR/bin/mnemo` and the tests are `BUILD_DIR/bin/mnemo_tests`. On Windows the binary is linked
statically, so it runs without the MSYS2 runtime. Make compares file times to the second: after a change of compiler
flags, start from an empty `BUILD_DIR`.

Generic code is compiled for baseline x86-64. Only `src/forces/wca_avx*.cpp` get `-mavx`, `-mavx2 -mfma` or
`-mavx512f`, and the binary picks a kernel at run time from CPUID, so one binary runs on any x86-64 CPU.
`mnemo -info` shows what the current CPU supports. The development machines (i7-9700 and Core Ultra 7 255H)
have AVX2 but not AVX-512, so the AVX-512 kernel is compiled there but can only be tested on a node that has it.

## Input

As in TITAN and PROMETHEUS, options live in an `arg.in` file:

    mnemo -a arg.in                         # read the file
    mnemo                                   # the same with ./arg.in
    mnemo -bench-forces -threads 4          # options on the command line

In arg.in each line holds `-option=value` or a bare flag such as `-bench-forces`, and `#` starts a comment.
On the command line the form is `-option value`. Options apply in order, so a later one wins, and `-a <file>`
may appear among command-line options. `mnemo -help` lists every option. `examples/run_dpd/arg.in` (MD) and
`examples/bench_forces/arg.in` (force timing) are templates. `examples/anchor_transfer/` holds the inputs and the
three stages (melt, liquid, quench) of the production runs of the anchor-transfer study, `examples/second_aging/`
those of the second-aging study, in which slabs age, lose their order in a pulse and age again.

## Output and restart

`-run` starts with Maxwell-Boltzmann velocities, every motif D (O with `-start-motifs=o`) and no sticker edge,
with the beads placed by `-start`:
- `lattice` (the default): a simple cubic lattice, which needs n^3 beads and is aligned (see Analysis);
- `gas`: chains grown as random self-avoiding walks at random places, for any bead count, for dilute systems
  and with no alignment. Random placement jams near density 0.75 (4096 beads in chains of 32); above that it
  refuses and the lattice start is the one to use.
- `slab`: the chains as a dense block across the whole x-y cross-section at `-slab-density` (0.85), centred
  in z, with the rest of the box empty, for direct coexistence: the dilute phase forms by evaporation.
  - The block is a lattice with round(Lx / a) sites per row, a = cbrt(1 / slab density), so that the rows
    tile the periodic cross-section, and with its layers spaced so that every full layer has the slab
    density.
  - The beads follow the lattice start's path, so every bond starts one spacing long. A bead count that is
    not a multiple of a layer fills the last layer in part: whole rows and part of one more.
  - It is aligned like the lattice start (see Analysis).
- `drop`: the chains as a ball at `-slab-density` in the middle of a cubic box, with the rest of the box empty.
  Every chain fills one cell of lattice sites along the path of the slab start, and the chains take the cells
  nearest to the centre, those at the same distance in an order drawn from the seed.

The box has the volume N / `-density`, a square cross-section and Lz = `-box-ratio` Lx: Lx = Ly =
cbrt(N / (density R)). R = 1, the cube, is the default, and the only shape the lattice and gas starts fill.
`-density` is that of the whole box, so a slab block fills the fraction density / slab density of Lz:
`-box-ratio=3 -density=0.28333 -slab-density=0.85` puts a cubic block in the middle third.

It writes into `-out` (formats in `docs/io_formats.md`):

| File | Content |
|---|---|
| `traj.mnm` | frames every `-traj-every` steps: positions on a grid of `-traj-quantum` (1e-3 sigma), the sticker graph, velocities with `-traj-velocities=on` |
| `events.mnm` | every accepted reaction (link, unlink, to O, to D) with its step, in the order applied |
| `energy.mnm` | energy rows every `-thermo-every` steps: energies, bath, conserved sum, momentum, graph counts, reaction counts |
| `stress.mnm` | with `-stress-every`: the pressure tensor P = -sigma and its kinetic, WCA, FENE, bend, sticker and DPD parts (`docs/stress.md`) |
| `checkpoint.mnm`, `checkpoint.prev.mnm` | full state every `-checkpoint-every` steps and at the end |
| `mnemo.log`, `arg.in` | the run log and the effective options |

All the binary files hold CRC-checked records. A file cut by a crash reads up to its last intact record.
A frame takes about 4.5 bytes per bead (4.1-4.5 in a 4096-bead run with stickers): bond vectors along each
chain, on an integer grid, bit-packed. Decoding is exact on the grid. A reaction event takes about 3 bytes,
an energy row 176, a checkpoint of 4096 beads 0.4 MB.

    mnemo -a arg.in -continue -steps 400000     # go on with the run in -out, up to step 400000
    mnemo -a quench.in -from run1/checkpoint.mnm -out quench1   # a new run from a checkpoint
    mnemo -export run1/traj.mnm -frames 0::10 -out run1/export  # NPY and CSV for analysis

- **`-continue`** goes on from the newest usable checkpoint.
  - It cuts every stream back to that checkpoint, so the continued run is the run it would have been, bit
    for bit, with any thread count.
  - The options must be those the run started with, apart from `-steps`, `-threads`, `-simd` and the start
    options (`-start`, `-jitter`, `-slab-density`, `-start-motifs`).
- **`-from`** starts a new run from a checkpoint, with the same topology and box (`-density`, `-box-ratio`)
  and any other option changed. The step counter goes on.
- Both refuse a checkpoint whose box `-density` and `-box-ratio` do not give.
- **`-max-hours X`** stops a run once X hours of wall time have passed, after the current step, with a checkpoint
  there and exit code 3; `-continue` then goes on bit for bit. A job with a time limit ends cleanly this way (like
  `gmx mdrun -maxh`). The option stays out of arg.in, so each job may give its own.
- **`-export`** writes energy and events as CSV, and frames as NPY (frames x beads x 3) plus CSV tables.
- The Python package `tools/mnemo_io` reads the files directly, with the standard library and numpy only:
  `import mnemo_io as mr; traj = mr.read_traj("run1/traj.mnm", frames=slice(0, None, 10))`.
  `py -X utf8 tools/mnemo_read.py FILE.mnm` prints a summary of a file.
- A lock directory, `mnemo.lock`, keeps a second run out of a directory in use.
- A new run refuses a directory that holds another run.

## Interventions

Four sets of options change one thing in a `-run` and leave the rest of the model as it is. All are off by default,
stay out of arg.in while they are off, and then change no bit of a run.
- **Friction in one layer** (`-zone-gamma X`): one more Langevin O step of rate X after the thermostat's, on the
  beads of one zone only. The zone is the core or the surface (`-zone-side`) of a slab normal to z of half-thickness
  `-zone-half`, and the two meet `-zone-depth` below the surface. `-zone-shape sphere` makes the body a droplet of
  radius `-zone-half` around its centre of mass. The step slows the zone and leaves the equilibrium state unchanged.
- **No new bonds** (`-new-links off`): every event that would make an edge is refused; edges break as before.
- **Barred pairs** (`-forbid-links FILE`): pairs of motifs linked in the checkpoint FILE may not link again once
  their edge has broken; every other pair links as usual.
- **Given pairs only** (`-only-links FILE`): a motif linked in the checkpoint FILE may link only to its partners
  there; the other motifs link among themselves as usual.

The last three break detailed balance on purpose. They measure what the refused bonds would have done.
`examples/second_aging/change_bonds.py` writes the files of pairs from two checkpoints.

## Analysis

    mnemo -analyze run1 -out run1/analysis      # every observable below, as CSV

`-analyze` computes the observables below. Definitions and choices are in `docs/analysis.md`.
- **Motion:** two-time MSD of beads and chain centres from ages t_w (frames 0, 1, 2, 4, ... or `-ages`), with
  the collective drift taken out, and its average over evenly spaced origins.
- **Memory:** Kaplan-Meier survival of bond lifetimes from the exact event log, and continuous survival and
  occupancy (rebinding allowed) of the bonds present at each age.
- **Network and overlap:** per frame, the free sticker slots P_u overall and in the slab's windows. From each
  age, the two-time overlap of pair distances of Takaki and Thirumalai (PNAS 2024) at log-spaced lags. Per age,
  the τ_c at which the overlap reaches 1/e, and τ_c P_u, which is constant in the trap model of aging (PRX Life
  2023).
- **Order, per frame:**
  - s;
  - O ladders: open paths and rings of O-O edges, with their length, straightness, the chains they join, and
    ends blocked by D motifs;
  - the largest eigenvalue of Q over the O motifs, globally and within `-order-radius`, each against its
    isotropic baseline;
  - Q over every motif.
- **Order events:** per frame, clusters of aligned O motifs (stickers within R_link, directions within 30°,
  bonded or not) with their size, Q, chains, bonds and whether they wrap around the box, against a null that
  shuffles the directions among the O motifs. With thresholds fixed on a control (`-order-size`, `-order-q`,
  `-order-persist`), T_order: the start of the first cluster that qualifies and persists, from the quench, or
  the censoring time. `mnemo -order-thresholds DIR` derives the thresholds from the runs of a control by a fixed
  rule and gives the control's false-alarm rate with them; `mnemo -order-survival DIR -a thresholds.in` applies
  them to a set of replicas: the Kaplan-Meier S(t), P(T_order <= T_obs) with bootstrap and Wilson intervals, and the
  restricted mean.
- **O-O components and the endpoint family:** with `-order-object component` the order events follow O-O
  components, the open ladders and rings of O-O edges, of at least `-order-size` motifs whose P̄2 (the mean of
  P2(t_a . t_b) over their edges) lies above every one of 20 shuffles of the frame's O directions.
  `mnemo -order-endpoints DIR -order-negatives DIR -order-bend-cost 3.6` evaluates the endpoints E(L, Dt) of the
  dg0 grid's MANIFEST on model and matched-control runs: the four criteria (background, specificity, sensitivity,
  commitment), the endpoint they choose, births and the largest component per frame.
- **Geometry:** the density profile along z from the centre of the slab (found by the circular mean),
  averaged over `-frames`, with columns for stickers and O motifs; per frame, the dense and dilute densities
  and the equimolar thickness of the slab.
- **Stress:** G(t) = (V / kT) <sigma(0) sigma(t)> over the five traceless components of a stationary stretch of
  stress.mnm (`-stress-skip`, `-stress-lag`), only where the system does not age (gate P1).

The lattice start is aligned (Q over every motif starts at 2/3, and is still 0.043 against 0.024 after
200 tau0 of a sticker-free melt of 4096 beads). Melt until it reaches its baseline before `-from` with
stickers on.

The slab start is aligned too. Without the attraction no slab holds: a WCA polymer has no cohesion, and the pilot
system spreads over the box with or without stickers. With `-attraction` 0.65 or 0.8, a sticker-free slab started
at 0.85 condenses to 0.70 or 0.80 with an empty dilute phase. It gets there after a swelling and a slow
contraction that take about 1500 tau0. Stickers switched on inside it keep it dense (docs/analysis.md). Leave the
frames before the slab has settled out of the measurement (`-frames`).

## Second link: risk rows, fits and scores

    mnemo -risk-rows runs -risk-npy on -threads 8 -out rows             # one rows file per run
    mnemo -risk-fit rows -threads 8 -out fit                            # coef.json and coef.json.sha256
    mnemo -risk-score systems -risk-coef fit/coef.json -boot 2000 -seed 1 -out score   # on new systems

These commands follow a free pair of motifs on two chains that already share a sticker edge (the anchor) until the
pair links, or not, within a horizon (`docs/analysis.md`, "Second link").
- **`-risk-rows`** writes, for frames in windows at set ages, one row per such pair: whether and when it links, the
  number of anchors, degrees and O labels, loops, and the backbone length Lraw of the best single path. With
  conductance 1 for backbone bonds and w for sticker edges it adds two effective resistances, R2 on the two chains
  alone and R on the whole network (Kron reduction to the sticker beads, then a Cholesky factor in the
  Grassmann-Taksar-Heyman form, which has no cancellation), and with `-risk-d2 on` the shortest path D2 on the
  two-chain graph. Every frame's graph is checked against the event log, the resistances against Rayleigh's bounds
  R <= R2 <= L and against a recomputation on the unreduced bead graph; a failed check stops the run.
- **`-risk-fit`** fits stratified Poisson models of the link (M0, ML, MR2, ML+R2, MR) by Newton's method with
  sums in a fixed order, and writes their coefficients with a SHA-256 hash.
- **`-risk-score`** reads a hashed coefficient file and scores its models on other systems: observed against
  expected events, calibration slope and log-likelihood gain, with replica bootstrap intervals (resamples from
  Philox counters or from a given index file) and a PASS, FAIL or INCONCLUSIVE verdict per system.

All three give the same bytes at any `-threads`.

## Validation

    mnemo -validate all -threads 12 -out validation
    mnemo -validate all -validate-seed 1 -validate-confirm validation -threads 12 -out validation_k1
                                                          # the repeat that confirms FAILs
    mnemo -validate t5 -validate-scale 0 -out refs        # the reference integrals alone

`-validate` runs the tests T4-T6 and the time-step test (`docs/validation.md`): reference
integrals of the same Hamiltonian, written a second time from its formulas, then replicas through `run_md`,
then `report.md` with a verdict per criterion.
- **T4**: two molecules in a box, P(bound) against the exact J2 / (V - B); with switching, the eight
  (z_a, z_b, edge) states; with DPD; at three time steps.
- **T5**: dilute O ladders against c_n = (J_n / 2) c_1^n with cluster integrals J_n from Rosenbluth growth,
  extrapolated to zero concentration; straightness of inner motifs.
- **T6**: the same with kappa_s = eps3 = 0 and A_OO = 1, which must not make straight ladders.
- **dt**: the model of the command line (`-a arg/system.in`), melted and quenched with stickers at dt and dt / 2
  from the same checkpoint, paired, +-5 %.

Intervals are jackknife intervals over independent units: the replicas of the runs, and batches of the references
that each sample their own conformations. A criterion whose interval is wider than its tolerance is reported as
underpowered instead of judged. A FAIL counts only when a repeat with another `-validate-seed` fails it too
(`-validate-confirm`). An interrupted validation continues where it stopped when started again.

## Conventions

- Reduced Lennard-Jones units: sigma = epsilon = bead mass = k_B = 1; time unit tau0 = sigma sqrt(m / epsilon).
- Positions are never wrapped into the box; every displacement uses the minimum image.
- WCA acts between every pair of beads, bonded pairs included (Kremer-Grest).
- `-attraction` lambda (0 by default) adds a non-specific attraction between every pair of beads, bonded pairs
  included: the Ashbaugh-Hatch split of a Lennard-Jones pair, lambda [U_LJ(max(r, 2^(1/6) sigma)) - U_LJ(r_c)]
  out to r_c (`-attraction-cutoff`, 2.5 sigma), with the WCA epsilon and sigma (`src/forces/params.hpp`).
  - WCA plus the attraction is a Lennard-Jones pair whose well is lambda epsilon deep, shifted to zero at r_c:
    lambda = 1 is the full pair cut at r_c. The energy is continuous; the force jumps by lambda F_LJ(r_c), 0.039
    lambda at 2.5 sigma.
  - Both options stay out of arg.in while lambda = 0, and such a run is the WCA run bit for bit: the same
    kernels and neighbour list (traj, energy, events, stress and checkpoints of two runs compared byte for byte
    against the build without the attraction).
  - With lambda > 0 the neighbour list reaches r_c + skin, 79 entries per bead at density 0.85 instead of 9.6,
    and a step costs 5-6 times as much. AVX2 has its own kernel; AVX CPUs use the scalar one and AVX-512 CPUs
    the AVX2 one.
  - Model v03 uses lambda = 0.65 (`examples/run_dpd/arg.in`), chosen from a slab scan of the pilot chains. It gives a dense phase of 0.70 with an empty dilute phase, and a liquid whose structure relaxes
    in about 65 tau0. At 0.8 the dense phase is 0.80 and relaxes about twice as slowly (docs/analysis.md). The
    option's default stays 0, model v02, so that older runs continue.
- The bend angle centred on bead c gets `kappa_spacer` when c belongs to no motif, otherwise `kappa_d` or
  `kappa_o` by the state of the motif that owns c.
- A FENE bond at or beyond R0 is an error, never a clipped force.
- Forces and energies do not depend on the number of threads: work is split into fixed blocks of whole chains,
  and block energies are added in block order. Binaries built by different compilers agree to rounding, not bit for
  bit, and their trajectories then separate as MD trajectories do.
- One step is B A O A F B J: half kick, half drift, thermostat over the whole step at fixed positions, half
  drift, forces, half kick, then the sticker reactions at fixed positions and momenta. When the reactions
  change the graph or motif states, the bending and sticker forces are redone at the same positions (WCA and
  FENE do not depend on them), so the next step's first half kick uses the forces of the new state. J thus
  sits between the two half kicks that meet at a step boundary, which keeps the splitting symmetric. Run
  before the forces, it gave each reacting bead an impulse (dt / 2m)(F_new - F_old), and the conserved
  energy drifted with the number of events (+0.05 per bead over 200 tau0 on 512 beads at bond rate 20).
- Sticker layer (`src/stickers/params.hpp` has the formulas): each motif has one sticker bead and at most two
  partners in an unlabelled simple graph shared by D and O. An edge costs U_link(r) + g_bind - eps w(r) A, with
  a Gaussian well w, the orientation factor A_OO for two O motifs, and a tether U_link that is flat up to
  r_f (`-link-flat`) and then rises as -nu ln(1 - x^2), x = (r - r_f) / (R_link - r_f) (`-link-nu`). The
  tether only keeps a link shorter than R_link. Its wall must be steep (nu about 30, like the backbone FENE):
  the earlier FENE form from r = 0 (nu = 2.25) let links cross R_link in long runs. Three O motifs joined by
  two edges add U_3 = -eps3 + kappa_s (1 + e_ab . e_ac), and an O motif costs dg0. The option defaults are
  kept so that older runs continue; `examples/anchor_transfer/` holds the parameters of the production model.
- Reaction step J: every pair of stickers closer than R_link and every motif has a Poisson clock that rings
  with probability 1 - exp(-rate dt) (Philox counter step, a, b). Rung events run in a random order, each
  accepted with min(1, exp(-dH / kT)), dH from the terms the event touches. Each event is in detailed balance
  with exp(-H / kT) at fixed positions and the random order makes the step reversible. The dH of accepted
  events goes to `bath`, since the jumps exchange energy with the heat bath.
- DPD thermostat (O step): Shardlow's sequential pair update. For each pair closer than `-dpd-cutoff` the
  relative velocity along the pair axis gets the exact Ornstein-Uhlenbeck update with rate gamma w_D(r) / mu,
  which keeps the pair's momentum and the Maxwell-Boltzmann distribution. `-dpd-weight=step` (w_R = 1) is the
  default: with the WCA-range cutoff the linear weight (1 - r/rc)^2 is about 0.003 at melt distances.
- Random numbers of the O step come from Philox4x32-10 counters (step, bead, bead), so a trajectory does not
  depend on the thread count. `bath` in energy.mnm is the energy handed to the bath (by the O step and by
  accepted reactions), and `conserved` = kinetic + potential + bath stays constant up to the O(dt^2) splitting
  error.
- Temperature counts 3N - 3 degrees of freedom for DPD and none (momentum is conserved and starts at zero),
  3N for Langevin.
- Stress (`docs/stress.md`): stress.mnm holds the pressure tensor P = -sigma, positive in compression;
  P = (sum m v v + W + W_DPD) / V with W = sum r F written through each term's separations, so that
  W_ab = -dU/d(eps_ba) for r -> (I + eps) r. The DPD part is the momentum the pair impulses move, averaged over
  the steps since the previous row; the Langevin control moves none between beads.

## Layout

    src/core      box, state arrays, aligned storage, version
    src/exec      thread executor on std::jthread
    src/simd      CPU feature detection and the choice of kernel
    src/model     topology (chains, motifs), the lattice, gas, slab and droplet starts
    src/forces    neighbour list, WCA and attraction kernels, FENE, bending, force field
    src/md        integrator, thermostats, velocities
    src/stickers  sticker graph, edge and triplet terms, reaction step
    src/stress    virial of every term, pressure tensor by part, stress.mnm rows
    src/rng       PCG32, Philox4x32-10
    src/io        record container, CRC-32C, bit packing, frame/graph/event/energy codecs, checkpoint, lock,
                  JSON, NPY, SHA-256
    src/analysis  MSD, bond survival and memory, O ladders and Q, aligned clusters and order events, O-O components
                  and the endpoint family, Kaplan-Meier, density profile, overlap, free slots, stress relaxation,
                  step-strain response, run readers; analysis/risk: the rows, fits and scores of the second link
    src/graph     frame graphs, Kron-reduced sticker chains, effective resistances, shortest paths, bead-graph
                  references
    src/linalg    Cholesky factor of the grounded Laplacian (scalar and AVX2 kernels)
    src/stats     bootstrap, calibration, stratified Poisson fits, fixed-order block sums
    src/validate  reference Hamiltonian, molecule sampler, pair and ladder integrals, statistics, T4-T6 and dt checks
    src/cli       arg.in and command-line parsing, option table
    src/app       commands (-info, -bench-forces, -run, -export, -analyze, -validate, -order-survival,
                  -order-thresholds, -order-endpoints, -strain-response, -risk-rows, -risk-fit, -risk-score), run
                  start and box, run output streams, the density, order-event and component tables of -analyze,
                  main
    tests         unit, finite-difference and restart tests (mnemo_tests [filter])
    tools         mnemo_io (Python reader of the output files), mnemo_read.py (its command line) and
                  strain_criteria.py
    docs          io_formats.md (output and checkpoint formats), analysis.md, validation.md, stress.md
    examples      arg.in templates and the inputs of the anchor-transfer and second-aging studies

The documentation was written alongside the studies that use the code. Some passages, and comments in the source,
refer to the study plan (plan v02, v03), to proposals and to locked analyses by name or date; those are records of
the studies and are not part of this repository. Every definition the code needs is stated in `docs/`.

## License

MIT (`LICENSE`).

## Citation

If you use MNEMOSYNE, please cite the release you used (`CITATION.cff`).
