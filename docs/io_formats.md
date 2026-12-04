# Output and checkpoint formats

`-run` writes into `-out`:

| File | Content | Size, 4096 beads, 1e5 tau0 |
|---|---|---:|
| `traj.mnm` | frames: positions, sticker graph, optionally velocities | about 180 MB |
| `events.mnm` | every accepted reaction, in the order applied | about 53 MB |
| `energy.mnm` | energy rows | about 17 MB |
| `stress.mnm` | pressure-tensor rows, with `-stress-every` only | 368 bytes per row |
| `checkpoint.mnm`, `checkpoint.prev.mnm` | full state for a bitwise continuation, two generations | 0.4 MB each |
| `mnemo.log` | run log, plain text, appended by every segment | small |
| `arg.in` | effective options | small |

The sizes assume a frame every 10 tau0, an energy row every tau0, and 0.35 accepted events per motif per
tau0 (the rate measured below; the real rate depends on the sticker parameters).

The binary files share one record container, one checksum and one recovery rule, and use only the C++
standard library. No record is compressed with a general-purpose codec: on MNEMOSYNE's data the encoding does
better than LZ4 (next section). The record header keeps a codec field, so a codec can be added later for one
record kind without breaking existing files.

## Measurements

The 4096-bead model (128 chains of 32 beads, 4 motifs of 4 beads per chain, density 0.85, DPD, dt = 0.005,
kappa 0.5/1/3, stickers with switch rate 0.5 and dg0 0.5), 20 tau0 after the lattice start, compared with LZ4
1.10.0 as PROMETHEUS ships it.

Positions, bytes per bead per frame:

| Encoding | Bytes | vs double |
|---|---:|---:|
| double | 24.09 | 1.0 |
| float32 | 12.05 | 2.0 |
| float32, byte-shuffled, LZ4 | 9.71 | 2.5 |
| int32 on a grid q = 1e-3 sigma, byte-shuffled, LZ4 | 6.17 | 3.9 |
| q = 1e-3, bond vectors, bit-packed (used) | 4.25 | 5.7 |
| the same, then LZ4 | 4.27 | no gain |
| q = 1e-2, bond vectors, bit-packed | 3.07 | 7.8 |
| q = 1e-3, change since the previous frame, bit-packed: frames 0.25 tau0 apart | 3.86 | |
| the same, frames 5 tau0 apart | 4.56 | |

- LZ4 finds little to match in coordinates. It shrinks float32 by only 1.24x, and gains nothing on a
  bit-packed frame.
- Bond vectors cost the same at either frame interval (4.25 and 4.24 bytes per bead).
- Changes since the previous frame win only when frames are less than about 1 tau0 apart. They would also
  need key frames, and would make each frame depend on the one before.

Other streams:

| Stream | Raw | LZ4 | Bit-packed |
|---|---:|---:|---:|
| sticker graph + z, bytes per bead (100 edges) | 1.125 | 0.271 | 0.059 (used) |
| event, bytes per event | 17 | 4.95 (shuffled columns) | 2.97 (used) |
| energy row, bytes per row (21 columns; the stream now has 22, 176 bytes) | 168 | 74.4 (shuffled columns) | |

## Record container

Every file is a sequence of records. A record is a 32-byte header followed by its payload, with no padding;
all values are little-endian.

| Offset | Type | Field |
|---:|---|---|
| 0 | char[4] | magic `MNMO` |
| 4 | u16 | record kind |
| 6 | u16 | payload codec: 0 = none (a reader stops at any other value) |
| 8 | u64 | MD step the record belongs to |
| 16 | u64 | payload size in bytes |
| 24 | u32 | CRC-32C of the payload |
| 28 | u32 | CRC-32C of bytes 0-27 |

Record kinds: 1 FILE, 2 TOPOLOGY, 3 SEGMENT, 4 FRAME, 5 GRAPH, 6 EVENTS, 7 ENERGY (a block of rows, in
energy.mnm and stress.mnm), and for checkpoints 8 STATE, 9 LISTS, 10 STICKERS, 11 TOTALS, 12 STREAMS, 13 END,
14 IMPULSES. CRC-32C is the Castagnoli CRC used by iSCSI and ext4: `crc32c("123456789") = 0xE3069283`.

- **FILE** comes first. Its payload is text, one `key=value` per line, then a line `[arg.in]` and the
  effective arg.in.
  - Every FILE has `format=mnemo`, `version=1`, `role` (traj, events, energy, stress or checkpoint) and `mnemo`
    (the program version).
  - The three streams add `run_start_step` and `run_start_time`. A `-from` run also adds `origin` and
    `origin_step`.
  - Each role then has its own keys (below). A checkpoint adds `kernel`.
- **TOPOLOGY** holds u32 values: chains, beads, motifs; then the chain starts (chains + 1 entries,
  increasing, so no chain is empty); then four whole arrays, one after another: the first bead, the last bead,
  the sticker bead and the chain of every motif. A reader needs no MNEMOSYNE code to know the chains.
- **SEGMENT** (text) marks every start of writing: the first start, each `-continue` and each `-from`. It
  records `step`, `time`, `reason` (new, continue, from), `kernel`, `threads` and `mnemo`.

**Reading.** A reader goes forward from the start of the file and stops at the first record whose magic,
header CRC, size or payload CRC fails. Everything after it is a cut tail or damage.
- Nothing scans backwards from the end of the file. PROMETHEUS 5c651c7 did, and lost resumes when the start
  of a record cut by a kill looked like a trailer (fixed in 183f5c0).
- Record kinds a reader does not know are skipped, since their size is in the header.
- A FILE with another `version` is refused.

## traj.mnm

FILE keys: `quantum`, `velocities` (on or off), and `velocity_quantum` when velocities are on. After FILE,
TOPOLOGY and SEGMENT, a FRAME is written at the run start and every `-traj-every` steps. The FRAME payload:

    u64 step, f64 time, f64 box[6]         lx, ly, lz, then three tilts that stay 0 until shear is added
    u32 beads, u32 chains, u32 contents    bit 0: graph, bit 1: velocities
    f64 q
    packed heads, packed bonds             (below)
    graph (bit 0)                          u32 motifs, z bitmask (bit a % 8 of byte a / 8 set: motif a is O),
                                           u32 edges, packed (a_k - a_(k-1)), packed b_k; edges a_k < b_k
                                           sorted by (a, b), a_0 measured from 0
    velocities (bit 1)                     f64 velocity quantum, packed zigzag(round(v / quantum)),
                                           planes x, y, z

**Positions.**
- Each coordinate goes onto the grid as an int32: Q = round(x / q).
- |x / q| must stay below 2^31 - 1, otherwise writing the frame is an error. At q = 1e-3 the limit is
  |x| < 2.1e6 sigma.
- For each plane x, y, z there are two streams:
  - heads: zigzag(Q) of the first bead of every chain;
  - bonds: zigzag(Q_i - Q_(i-1)) for every other bead i, along its chain.
- All heads of the three planes come first, then all bonds of the three planes.
- zigzag(n) = (n << 1) ^ (n >> 31) maps 0, -1, 1, -2, ... to 0, 1, 2, 3, ...

**Packing.**
- Values go in blocks of 128. Each block starts with one byte holding the bit width w of its largest value
  (0-32), followed by its values at w bits each, low bits first.
- The last block may hold fewer than 128 values.
- A FENE bond is shorter than R0 = 1.5 sigma, so at q = 1e-3 a bond component needs at most 12 bits.

**Precision.**
- Decoding sums integers along each chain, so it returns Q exactly; no error builds up along a chain.
- A decoded position is q·Q, within q/2 of the true value. At q = 1e-3 the RMS error is q/sqrt(12) =
  2.9e-4 sigma, and the MSD is biased by q²/2 = 5e-7 sigma².
- The grid spacing is the same everywhere. A float32 step grows with |x|, and unwrapped coordinates drift.
- Frames are for structure and dynamics, not for recomputing energies or forces. A WCA force of about 24
  epsilon/sigma at contact, times 3e-4 sigma, is an error of 1e-2 epsilon per pair. The checkpoint holds full
  precision.

## events.mnm

After FILE, TOPOLOGY and SEGMENT, each segment starts with a GRAPH record: the graph part of a frame (z
bitmask and edge list) at the segment's first step. EVENTS records follow. Their payload:

    u64 first step, u32 count
    packed step differences (the first from the first step), packed kinds (0 link, 1 unlink, 2 to O,
    3 to D), packed a, packed b + 1 (0 for a switch); a < b for links and unlinks

- An event's step counts the steps done when it happened: the state after that many steps, and every later
  frame, include it.
- The log holds every accepted event, in the order the reaction step applied them. Replay needs that order,
  because a link is legal only if both motifs have a free slot at that moment.
- Refused events go only into the energy rows' `refused` count.
- A block is written once it holds 4096 events or more, before every frame and at every checkpoint. A step's
  events go in together, so a block can exceed 4096 by one step's worth.

## energy.mnm

FILE key `columns`: `name:type` pairs separated by commas, with type u64 or f64. The columns are:

- step, time, temperature, kinetic, wca, fene, bend, sticker, potential, bath, conserved, px, py, pz;
- edges, oo_edges, o_motifs;
- links, unlinks, to_o, to_d, refused (cumulative accepted and refused reactions).

The ENERGY payload is a u32 row count and a u32 column count, then the columns one after another, 8 bytes
per value: a u64, or the bits of an f64.

- A row is taken at the run start and every `-thermo-every` steps.
- A block is written at 256 rows and at every checkpoint.
- Readers find columns by name, so new columns can be added later.

## stress.mnm

Written with `-stress-every=N` (N > 0): the pressure tensor P = -sigma (the momentum flux, positive in
compression) and its parts, each an energy per volume (definitions in `docs/stress.md`). The layout is that of
energy.mnm: FILE key `columns`, then ENERGY records holding blocks of rows (256 rows, and at every checkpoint).
The FILE record adds `volume` and `kt`, which G(t) needs. The columns:

- step, time, dpd_steps (u64: the steps the DPD part averages; 0 in a run's first row), pressure
  ((P_xx + P_yy + P_zz) / 3);
- `p_xx p_yy p_zz p_xy p_xz p_yz`: the symmetric part of P;
- the same six for each part, which add up to P: `kinetic_*` (sum m v v / V), `wca_*`, `fene_*`, `bend_*`,
  `sticker_*` (W / V of each term), `dpd_*` (the DPD impulses of the steps since the previous row, per volume and
  time).

A row is taken at the run start and every N steps from it, of the state after that step. A row takes 368 bytes:
every 10 steps of dt = 0.005, 7.4 MB per 1000 tau0.

## Checkpoint

The records:

    FILE      text: format keys, kernel=<simd kernel>, then the effective arg.in
    TOPOLOGY  as in the streams
    STATE     u64 step, f64 time, u64 run start step, f64 run start time, f64 box[3], u32 beads,
              f64 planes x y z vx vy vz fx fy fz
    LISTS     f64 box[3], u32 beads, f64 planes x y z: positions of the last neighbour-list build
    STICKERS  u32 motifs, u8 state per motif, then two u32 partner slots per motif (0xFFFFFFFF when empty)
    TOTALS    f64 bath energy, f64 reaction energy, u64 links, unlinks, to O, to D, refused
    STREAMS   u32 count, then per stream: u32 name length, name, u64 bytes, records, last step, last offset
    IMPULSES  with stress output only: u64 steps, f64 virial[9] (xx xy xz yx yy yz zx zy zz), the DPD impulses
              summed since the last stress row, which the next row averages
    END       empty; a checkpoint without it is incomplete

**Writing.**
1. The blocks of events and energy rows still in memory are written, and every stream is flushed, so each
   recorded length ends on a record boundary.
2. The new checkpoint is written to `checkpoint.tmp`.
3. `checkpoint.prev.mnm` is removed and `checkpoint.mnm` is renamed to it.
4. `checkpoint.tmp` is renamed to `checkpoint.mnm`.

A complete checkpoint therefore exists at every moment. `-continue` considers all three files, takes the one
with the latest step whose CRCs check out and whose streams still reach its marks, and falls back to an older
one otherwise.

**Bitwise continuation.**
- The random numbers are Philox counters on (seed, step, i, j), so there is no RNG state to save.
- The neighbour list is saved. The AVX kernels add a bead's forces in SIMD lanes, and a pair's lane depends on
  its place in the list, pairs beyond the cutoff included. A list rebuilt at the restart step would change the
  rounding.
  - LISTS stores the positions of the last build, and the restart rebuilds the list from them.
  - The sticker candidate list is rebuilt at every reaction step and needs no record.
- The restart recomputes the forces and compares them bit for bit with the stored ones.
  - If they differ with the same kernel, the run stops: the checkpoint missed some state.
  - With another kernel the run goes on with a note in `mnemo.log`, because the kernels differ at about 1e-15.
- The thread count may change: forces and energies do not depend on it.
- With stress output, IMPULSES holds the DPD impulses of the steps since the last stress row, so that the
  continued run's next row averages the same steps. Readers accept checkpoints with and without it.

**Durability.**
- The standard library has no fsync.
- A killed process (walltime, out of memory, Ctrl+C) leaves the operating system's cache intact, so the files
  match the checkpoint.
- After a power loss or a node crash, the newest checkpoint or a stream tail can be missing. The checks above
  then fall back to the previous checkpoint. If no checkpoint fits, the run stops and names what is short.
- Protection against node crashes too would take one platform call (fsync, FlushFileBuffers) in one file.

**Directory lock.** `mnemo.lock` is a directory, created with `std::filesystem::create_directory` (atomic on
every file system) and removed at exit.
- A second run aimed at the same directory stops with a message.
- A lock left by a crash has to be removed by hand once no run uses the directory. The standard library has
  no advisory lock that would let a stale one be told apart.

## Restart

`-steps` counts steps from the start of the run: step 0 for a new run, the checkpoint's step for a `-from`
run.

**`-continue`** goes on with the run in `-out` up to step start + `-steps`.
- The options must be those the run started with, except `-steps`, `-threads`, `-simd`, `-from` and the start
  options (`-start`, `-jitter`, `-slab-density`, `-start-motifs`).
- The checkpoint's box must be the one `-density` and `-box-ratio` give, as for `-from`. `-box-ratio=1` is
  not written into arg.in, so the arg.in of a cubic run reads as it did before the option existed.
- Each stream is cut back to the checkpoint's mark, which also drops a cut record left by a crash, and gets a
  SEGMENT record; events.mnm also gets a GRAPH record.
- No frame or energy row is written twice.
- When the run is already at its end, nothing changes.

**`-from=<checkpoint>`** starts a new run in a new directory, for example a quench.
- The topology must match the checkpoint's. `-density` and `-box-ratio` must give its box, each edge to 1e-12
  of it.
- Every other option may change: kt, dt, gamma, thermostat, rates, eps, dg0, kappa, tether, stickers on or
  off.
- The step counter goes on from the checkpoint, so Philox counters never repeat for one seed.
- Bath energy, reaction energy and reaction counts start again from zero.
- FILE records `origin` and `origin_step`.
- Time is t_origin + (step - step_origin)·dt, never accumulated.
- With the parent's seed the child sees the random numbers the parent would have seen (common random
  numbers). Independent replicas need different seeds.
- The neighbour list is built anew, so a child with the parent's options is the parent's run only to the last
  bits, and then apart: common random numbers, not a bitwise copy. `-continue` restores the list and is the run.
- `-strain-axis` and `-strain-hencky` deform the checkpoint's state once before the first step (`docs/stress.md`,
  "Step strain"). The checkpoints of such a run hold the strained box; `-continue` expects that box, and the two
  options are fixed like the others. A strained checkpoint is not a start for another `-from`.
- The start protocol for stickers: equilibrate the backbone with `-stickers=off`, then `-from` with stickers
  on.

A new run refuses a directory that holds `traj.mnm`, `events.mnm`, `energy.mnm`, `stress.mnm` or a checkpoint.

## Reading the files

- `mnemo -export <file> [-frames first:last:stride] [-out dir]` writes:
  - energy and stress: `<stem>.csv`;
  - events: `<stem>.csv` with columns step, kind, a, b. The kinds are link, unlink, to_o, to_d, and graph_edge
    and graph_o for the GRAPH snapshots; b is -1 when there is no partner.
  - frames:
    - `<stem>_positions.npy` (float64, frames x beads x 3);
    - `<stem>_frames.csv` (frame, index, step, time, box);
    - `<stem>_graph.csv` (frame, step, edge or o, a, b);
    - `<stem>_velocities.npy` when frames hold them.
  - a checkpoint: a summary on stdout.
- The C++ readers are in `src/io`.
- The Python package `tools/mnemo_io` reads every record kind directly, with the standard library and numpy
  only: `read_traj` (any subset of frames), `read_events`, `read_energy`, `read_stress` (with `tensor(part)`,
  rows x 3 x 3), `read_checkpoint` and `scan`.
  - It checks the payload CRC by default and stops where the C++ reader stops, with the same message.
  - It decodes about 8,000 frames of 512 beads per second.
  - `tools/mnemo_read.py` prints a summary of a file.
  - It was checked against `-export`: positions and velocities bit for bit, CSV values at full precision, on
    damaged files and on 122 fuzzed ones; stress.mnm on all 46 columns of a run, and a checkpoint's IMPULSES.

## Options

| Option | Default | |
|---|---|---|
| `-traj-every` | 1000 | steps between frames; 0 writes no trajectory |
| `-traj-quantum` | 1e-3 | grid spacing of positions, sigma |
| `-traj-velocities` | off | store velocities in frames |
| `-velocity-quantum` | 1e-3 | grid spacing of velocities, sigma / tau0 |
| `-thermo-every` | 100 | steps between energy rows |
| `-checkpoint-every` | 100000 | steps between checkpoints; one is always written at the end |
| `-stress-every` | 0 | steps between stress rows; 0 writes no stress.mnm (and leaves the option out of arg.in) |
| `-continue` | | go on with the run in `-out` |
| `-from` | | start a new run from this checkpoint |
| `-strain-axis`, `-strain-hencky` | x, 0 | a step strain of a `-from` run when it starts; written to arg.in only when E is not 0 |
| `-export`, `-frames` | | see above |

## Tests

- `tests/test_io.cpp`:
  - CRC-32C check value;
  - packing at every width from 0 to 32, including a partial block;
  - a frame round trip returns the grid exactly and fails on out-of-range coordinates;
  - events, energy blocks and topology round trip, and a topology with an empty chain is refused;
  - the reader stops at a cut tail and at a damaged record;
  - a checkpoint round trips, and a damaged one falls back to the previous;
  - the directory lock admits one run.
- `tests/test_restart.cpp`:
  - 600 steps in one run equal, bit for bit, 300 steps plus a crash plus a continuation. The crash leaves a
    cut record at the end of traj.mnm and a damaged newest checkpoint; the continuation uses another thread
    count. Frames with velocities, reactions, energy rows, stress rows (every 7 steps, so that the checkpoint
    used falls inside a row interval) and the final state with its IMPULSES record all match.
  - A `-from` run starts at its parent's step.
  - A new run refuses a used directory, a continuation refuses changed options, and a continuation already at
    its end leaves the files alone.
  - A trajectory export of a file with a damaged frame 3 holds frames 0-2, and nothing when asked for frames
    from 4 on; its NPY header counts exactly the frames it holds.
- `tests/test_slab.cpp`: a slab run in a box three times longer than wide, continued bit for bit on another
  thread count with other start options; `-from` and `-continue` refuse another `-box-ratio` or `-density`.
