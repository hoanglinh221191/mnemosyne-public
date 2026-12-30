# Changelog

## 0.3.0

- `-start=drop`: a droplet in a cubic box.
- `-zone-gamma`, `-zone-side`, `-zone-depth`, `-zone-half`, `-zone-shape`: a friction on the core or the surface layer
  of a slab or a droplet.
- `-new-links off`: runs in which bonds only break.
- `-forbid-links FILE` and `-only-links FILE`: rules on which pairs of motifs may bond, given as a checkpoint.
- `examples/second_aging/`: the inputs of the second-aging study and a script that removes bonds from a checkpoint.
- The Linux and Windows archives include `tools/mnemo_io`, the Python reader, which that script needs.
- Runs without the new options are unchanged, bit for bit, and runs of 0.2.0 can be continued.

## 0.2.0

First public release, under the MIT license.

- MD engine: Kremer-Grest chains with an optional Ashbaugh-Hatch attraction, a sticker layer of valence two with
  D <-> O motif switches, the BAOAB integrator with the DPD pair thermostat (Shardlow), and a reaction step of
  Poisson clocks with Metropolis acceptance. Results do not depend on the thread count, and checkpoints continue a
  run bit for bit.
- Output in CRC-checked binary records (trajectory, every accepted event, energy, stress, checkpoints) and the
  Python reader `tools/mnemo_io`.
- Stress tensor by term, G(t) of a stationary stretch, and step strain (`-strain-axis`, `-strain-hencky`,
  `-strain-response`).
- Analysis (`-analyze`, `-order-*`): MSD, bond survival, O ladders, Q, order events, O-O components, density
  profiles.
- Second-link analysis: `-risk-rows` (risk set with effective resistances R2 and R, and with `-risk-d2` the
  shortest path D2), `-risk-fit` (stratified Poisson models) and `-risk-score` (scoring of locked models with a
  replica bootstrap). The verdicts of `-risk-score` are written as PASS, FAIL and INCONCLUSIVE.
- Validation: unit tests and `-validate` (T4-T6 against reference integrals, and the time-step test).
- `examples/anchor_transfer/`: the inputs of the production runs of the anchor-transfer study.
