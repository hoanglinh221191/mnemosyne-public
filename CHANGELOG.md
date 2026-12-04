# Changelog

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
