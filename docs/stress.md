# Stress tensor

    mnemo -a arg.in -stress-every 10                         # pressure-tensor rows in stress.mnm
    mnemo -analyze run1 -stress-skip 100 -stress-lag 20      # G(t) of a stationary stretch, stress_acf.csv

Plan v02, section 8: the microscopic stress as the derivative with respect to an affine deformation, with the
peculiar kinetic part, the backbone, the non-bonded and the orientational many-body terms, and the DPD
contributions to the momentum flux, its sign checked by mechanical work. The file format is in
`docs/io_formats.md` (stress.mnm), G(t) in `docs/analysis.md`.

## Sign convention

stress.mnm holds the pressure tensor P, the momentum flux: positive in compression. The Cauchy stress is
sigma = -P, positive in tension; the shear stress of rheology is sigma_xy = -P_xy, positive for a positive shear
strain. The pressure is p = (P_xx + P_yy + P_zz) / 3.

    P_ab = (1 / V) [ sum_i m v_ia v_ib  +  W_ab  +  W_ab^DPD ]

- **W** is the configurational virial, W_ab = sum_i r_ia F_ib. Every term is written through the separations it
  depends on, each taken through the minimum image (s = r_j - r_i):

      W = - sum over separations s of  s (x) dU/ds

  For a pair this is r_ij (x) f_ij, with r_ij = r_i - r_j and f_ij the force on i. Within a term the positions
  are thus continuous, and for a cluster without periodic images W = sum_i (r_i - c) (x) F_i for any c.
- **Mechanical work.** Under the affine deformation r -> (I + eps) r of every separation (a periodic box deforms
  with them), dU = - sum_ab W_ba eps_ab to first order: W_ab = -dU/d(eps_ba), and dU = V sigma : eps for the
  configurational part. A network under tension (sigma_xx > 0) gains energy when stretched further along x.

## Terms

| Term | Separations | Virial |
|---|---|---|
| WCA | every pair within 2^(1/6) sigma, bonded pairs included; with `-attraction`, every pair within r_c, with lambda times the LJ force beyond the core | f/r r_ij (x) r_ij, positive for the repulsion |
| FENE | bond b = r_(i+1) - r_i | -k / (1 - b^2 / R0^2) b (x) b, tension |
| bending | a = r_c - r_(c-1), b = r_(c+1) - r_c | -a (x) dU/da - b (x) dU/db |
| sticker edge | v between the stickers; for A_OO also d_a, d_b, first to last bead of each motif | -v (x) dU/dv - d_a (x) dU/dd_a - d_b (x) dU/dd_b |
| U_3 | v_ab, v_ac from the centre motif's sticker | -v_ab (x) dU/dv_ab - v_ac (x) dU/dv_ac |
| dg0, g_bind | none (no force) | 0 |

- The edge term is a six-bead term when both motifs are O: A_OO depends on the sticker separation and on both
  motifs' directions.
- Every term depends on its separations through rotation-invariant combinations, so its torque vanishes and W
  is symmetric up to rounding. The rows store the symmetric part.
- The gradients are those the forces use: bending through `forces/bend_angle.hpp`, the sticker terms through an
  optional virial sink of `stickers/terms.cpp`. The WCA virial is a scalar pass over the neighbour list, each
  pair once, whichever kernel computes the forces; FENE repeats its two-line formula.

## DPD part

The O step changes every pair (i, j) closer than the DPD cutoff by an impulse dp_ij = m dv e_ij on i and -dp_ij
on j (Shardlow's sequential update), at the positions of the half step. The impulse carries momentum dp_ij from
j to i across every plane between them; averaged over the planes of the box (Irving-Kirkwood), the step
transports r_ij (x) dp_ij / V. Divided by dt it is the discrete form of the virial of the dissipative and random
pair forces, r_ij (x) (F^D + F^R) / V, since dp_ij -> (F^D + F^R) dt as dt -> 0. A row holds its average over
the n steps since the previous row:

    P^DPD = 1 / (V n dt) * sum over those steps, and over each step's pair updates, of r_ij (x) dp_ij

- An average over the interval, not the flux of the row's own step. The random impulses are white noise, of
  variance 2 gamma w kT dt per pair and step, so their flux dp / dt has variance 2 gamma w kT / dt; averaged over
  n steps it falls as 1 / (n dt), so that the trapezoid area of its lag-0 spike in G(t), (n dt / 2) times the
  variance, does not depend on -stress-every. One step's flux sampled every n steps would weigh that spike n
  times too much.
- The impulses of an interval cut by a checkpoint are saved in it (record IMPULSES), so a continued run writes
  the same rows.
- In equilibrium the part averages to zero. The splitting leaves a bias of order dt: the O step acts at positions
  advanced by v dt / 2, which correlate with the velocities it damps. The leading term is -gamma w kT dt / (3m) in
  the pressure per pair within the cutoff and per volume, about -0.004 for a melt at density 0.85 and
  dt = 0.005; the measurement below cannot resolve it.
- The Langevin control (friction and noise against a fixed background) moves momentum between each bead and the
  background, not between beads: an external force density, not a flux. Its part is zero, as with no thermostat.
- The reaction step J changes the graph at fixed positions and momenta and moves no momentum. The configurational
  stress changes at once with the forces; nothing resets it (plan v02, section 8).

## Kinetic part

sum_i m v_i (x) v_i with the full-step velocities (after the second half kick), those of the kinetic temperature
in energy.mnm. They are the peculiar velocities: no flow is imposed, so the streaming velocity is zero (DPD and
plain dynamics keep the total momentum at zero; the Langevin background is at rest). A sheared box (Lees-Edwards,
not yet) has to subtract its streaming profile. Under DPD the trace of the kinetic part of P is
3 rho T (N - 1) / N, with T the kinetic temperature over 3N - 3 degrees of freedom.

## Timing and cost

A row at step n holds the kinetic and configurational parts of the state after step n (positions, full-step
velocities, the graph and motif states after the reaction step), and the DPD impulses of the steps since the
previous row. A run's first row has `dpd_steps` = 0 and no DPD part.

- Positions and velocities are the same with stress output on or off (200 steps compared bit for bit), and the
  rows do not depend on the thread count: the backbone virial uses the force field's fixed blocks of whole
  chains, the sticker terms run in motif order, and the DPD impulses are summed inside the serial sweep.
- A row costs about 30 % of a step: 4096 beads with stickers on one thread took 520-650 ns per bead and step
  without stress output and 23-33 % more with a row every step (ABBA order on the loaded development laptop),
  so a row every 10 steps costs about 3 %. Most of it is the scalar WCA pass. The DPD impulses are summed on
  every step while stress output is on, which is within these figures.

## Step strain

    mnemo -a arg.in -from checkpoint_tw.mnm -strain-axis y -strain-hencky 0.05 -stress-every 10 -out plus_y
    mnemo -strain-response pairs.txt -out response      # docs/analysis.md, "Step strain"

Plan v03, section 7: in an aging system G(t_w + t, t_w) comes from the response to a step strain at the age t_w, not
from a stationary autocorrelation. A run started `-from` a checkpoint with `-strain-hencky E` deforms that state once,
before its first step:

- the volume-preserving extension by the Hencky strain E along `-strain-axis` a, F = diag(e^E, e^(-E/2), e^(-E/2)) in
  the order a and the two other axes (det F = 1): box edges and unwrapped positions times F, so every minimum-image
  separation, across the boundary too, maps to F s, and the box stays orthorhombic (a shear would need a tilted box);
- velocities times F^-T = diag(e^-E, e^(E/2), e^(E/2)), the canonical map that keeps the momenta pi = F^T p conjugate
  to the scaled positions s = F^-1 r. It is the impulse of a step strain in the SLLOD equations. The total momentum
  stays zero.

The branch then runs in the strained box at fixed volume. Its arg.in holds the two options; its checkpoints hold the
strained box, which the box check of `-continue` expects, so a continued branch is the same run bit for bit and is
not strained again. A checkpoint of a strained branch is no start for another `-from` (its box is not the run's).

**Response.** In the scaled variables (s, pi) the strain leaves the phase point unchanged and turns the Hamiltonian
into H - V eps : P^H, with eps = diag(E, -E/2, -E/2) and P^H the pressure tensor of the Hamiltonian (kinetic and
conservative parts). From an equilibrium of H, for any Markov dynamics that keeps the Boltzmann distribution (DPD,
the reaction step with its detailed balance), the response to first order is

    N(t) = -3 G_step(t) E,    G_step(t) = (V / 3kT) < N(t) N^H(0) >,    N = P_aa - (P_bb + P_cc) / 2

With N the stress without its DPD part, G_step is the autocorrelation `g_no_dpd` of `-analyze` at every lag, lag 0
included (up to the isotropy of the liquid, which `g_no_dpd` averages over). Kept velocities would give the
cross-correlation with the configurational part alone: on the two probe runs of the design it fell short of the
autocorrelation by rho kT (0.66) at lag 0 and oscillated with the bond vibration up to 0.3 tau0. With the DPD part in
N the response gains the correlation of the DPD flux with the conservative stress, about -1.2 to -1.6 at lags of
0-0.10 tau0 and zero within the noise from 0.15 tau0. In an aging run there is no such identity: the pair +E, -E
gives G(t_w + t, t_w) = -[N+(t) - N-(t)] / (6E), the background stress and every even order of E cancel, and the even
part [N+ + N-] / 2 - N0 against the run without strain measures the second order.

**Refusal.** A FENE bond at or beyond R0, or a sticker tether at or beyond R_link, after F would start the run with an
infinite energy: the run stops with a message naming the bond, before it writes anything but mnemo.log. Over the 48
runs of the dg0 grid (240,048 frames, every axis, +-0.025 and +-0.05) no frame would be refused: the longest tether
was 1.381 sigma, 1.43 after E = 0.05, and the longest FENE bond 1.29 after the strain.

**Size of the step.** On the 48 final checkpoints of that grid the stiff terms alone (WCA, the attraction, FENE) give
an instantaneous modulus of 48.7 at E -> 0. Its odd part grows by 0.35 % at E = 0.025 and 1.75 % at E = 0.05 (7.5 % at
0.1), the even part is about E times the odd part, and the energy put in is 1.5 G E^2 V: 0.065 and 0.26 kT per bead at
0.025 and 0.05. Every bond is displaced at once and in phase, so most of that energy shows as kinetic energy a quarter
of a bond period later (about 0.04 tau0) before DPD takes it out. Branches of 20 tau0 along x, y and z from one
checkpoint of the h2 model at dg0 +0.5 (density 0.7), against the run that went on without strain: at E = 0.05 the
kinetic temperature was 10.0 % above the parent's at 0.05 tau0, 6.6 % at 0.5, 2.0 % at 1 and below 1 % from 2 tau0; at
E = 0.025, 2.4 % at 0.05 tau0. A lattice start at density 0.85, 1 tau0 old (1.5 G E^2 V = 0.6 kT per bead at 0.05),
ran up to 35 % hotter. The same branches gave G at the strain of 51.37 (E = 0.05) and 50.64 (0.025), 1.4 % apart as the
stiff terms predict, against 51.0 from the parent's own N autocorrelation and 50.2 from its five-component G(0). The
bond nonlinearity is gone once the bond stresses relax (below 0.3 tau0); the heat is even in E and does not enter G
at first order.

## Checks

`tests/test_stress.cpp`, `tests/test_strain.cpp` and `tests/test_restart.cpp`:

| Check | Result |
|---|---|
| -dU/d(eps_ab) by five-point differences of the engine's energies (ForceField::compute, StickerModel::energy) against W_ba, all nine components, a cluster of five chains with O-O edges with A_OO, a U_3 triplet, D-O and D-D edges, bending on spacer and motif beads, WCA and FENE | worst 9e-11 relative to the largest component; the tether, the well with A_OO (a0 = 0) and U_3 also one at a time |
| the same for the box and positions of a linked periodic melt (512 beads, 64 edges, 8 of them across the boundary) stretched along x, y, z | WCA 4e-9, others below 4e-11 |
| both again with the attraction (lambda 0.6), r_c put where no pair comes within 1e-3 (cluster) or 2.4e-4 (melt) of it, since its force jumps there | WCA 5e-12 (cluster), 2e-9 (melt) |
| antisymmetric part of each term's W | 1e-16 of its largest component |
| W against sum_i (r_i - c) (x) F_i with the forces of the scalar, AVX and AVX2 kernels, without and with the attraction | 3e-16, 6e-16 |
| backbone virial, 1 against 3 threads, without and with the attraction; stress.mnm of a 300-step run with reacting stickers, 1 against 3 threads | bit for bit |
| one DPD sweep on a cluster: sum_i (r_i - c) (x) m dv_i against the impulse virial | 5e-15 (step weight), 2e-14 (linear) |
| melt, 512 beads, density 0.85, kT 1, DPD, 20 tau0 after 5 tau0 | P = 4.86 +- 0.06 (halves 4.83 +- 0.11, 4.90 +- 0.06); DPD part -0.004 +- 0.010 |
| interaction-free gas, Langevin (gamma 10), density 0.1, 40 tau0 | P = 0.09993 +- 0.00018 against rho kT = 0.1 |
| 600 steps against 300, a crash and a continuation from a checkpoint 3 steps into a 7-step row interval | stress.mnm and the final IMPULSES record bit for bit |
| step strain along x, y, z of a linked melt (512 beads, edges across the boundary): bonds and tethers against F s, velocities against F^-T, -E after +E | 1.8e-15 |
| dU/dE by five-point differences of the engine's energies on states strained by the step-strain code, against -V N_conf from the virial, the h2 sticker set (26 O-O edges, 14 U_3 triplets), without and with the attraction | 1.7e-9 relative to the largest component of W |
| a branch -from a checkpoint with E = 0.05, straight against -from and -continue | box F L, bit for bit; another -from of its checkpoint and a continuation without the strain options refused |

By hand (runs of 512 beads, kappa 0.5 / 1 / 3, no stickers, DPD): over 400-600 tau0 after the lattice start,
P = 5.0006 +- 0.013, G(0) = 66.1 without the DPD part (90.9 with it, rows every 2 steps), and the integral of G to
1 tau0 2.50 +- 0.14. From the same start, 100 tau0 at dt = 0.005 and at dt = 0.0025: P = 5.0125 +- 0.014 and
5.0110 +- 0.014, G(0) without DPD 65.8 +- 0.7 and 66.4 +- 1.0, and the integral of G to 1 tau0 2.33 +- 0.16 and
2.99 +- 0.30 (ten blocks of 10 tau0): two standard errors apart, which runs this short cannot settle; the
time-step test of -validate has about 200 times the data.

Not yet: shear and triclinic boxes, Lees-Edwards; a per-chain conformation tensor; local (spatially resolved) stress.
The check of the step strain against Green-Kubo in equilibrium (A1 and A2 of the stationary dt test) needs
cluster-scale runs and is not part of this document.
