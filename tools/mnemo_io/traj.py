"""traj.mnm: frames (docs/io_formats.md, "traj.mnm"), decoded in batches with numpy."""
from __future__ import annotations

import struct
from dataclasses import dataclass

import numpy as np

from .bitpack import BATCH, PAD, block_arrays, unzigzag, walk
from .container import FRAME, FormatError, need, payload_of
from .model import Graph, decode_graphs, graph_notes, note_graph
from .stream import Stream, open_stream, stream_fields

_FRAME = struct.Struct("<Qd6dIIId")  # step, time, box[6], beads, chains, contents, q
_F64 = struct.Struct("<d")


@dataclass(kw_only=True, repr=False)
class Trajectory(Stream):
    """Frames of a traj.mnm: arrays over the selected frames F."""
    frame_count: int                     # intact frames in the file
    index: np.ndarray                    # (F,) the selected frames' indices among them
    step: np.ndarray                     # (F,) uint64
    time: np.ndarray                     # (F,) float64
    box: np.ndarray                      # (F, 6) lx, ly, lz and three tilts (0 until shear exists)
    quantum: np.ndarray                  # (F,) grid spacing q
    positions: np.ndarray                # (F, beads, 3) float64: q * round(x / q)
    velocities: np.ndarray | None        # (F, beads, 3) float64 when the frames hold velocities
    velocity_quantum: np.ndarray | None  # (F,)
    z: np.ndarray | None                 # (F, motifs) uint8 O states, when the frames hold the graph
    edges: list | None                   # per frame: (edges, 2) uint32, a < b, sorted

    def graph(self, k):
        """Graph of the k-th selected frame."""
        return Graph(self.z[k], self.edges[k])


def _select(n, frames):
    if frames is None:
        return np.arange(n)
    if isinstance(frames, slice):
        return np.arange(n)[frames]
    index = np.asarray(frames, np.int64).reshape(-1)
    if index.size and (index.min() < -n or index.max() >= n):
        raise IndexError(f"frame index out of range: the file holds {n} intact frames")
    return np.where(index < 0, index + n, index)


def _decode_frames(chunks, topology, layout, index, contents):
    """A batch of FRAME payloads -> dict of arrays; contents is what earlier frames held, or None."""
    beads, chains = topology.beads, topology.chains
    length, heads, bonds, chain_start = layout
    data = b"".join(chunks) + PAD
    notes = dict(graph_notes(), heads=([], [], []), bonds=([], [], []), vel=([], [], []))
    steps, rows, vq = [], [], []
    end = 0
    for i, chunk in zip(index, chunks):
        base, end = end, end + len(chunk)
        try:
            need(base + _FRAME.size, end)
            step, *row, n, c, parts, q = _FRAME.unpack_from(data, base)
            if n != beads or c != chains:
                raise FormatError(f"a frame of {n} beads in {c} chains does not fit a topology of {beads} beads "
                                  f"in {chains}")
            if parts & ~3:
                raise FormatError(f"a frame says it holds parts {parts:#x} that this version does not know")
            if not q > 0.0:
                raise FormatError("a frame has a grid spacing that is not positive")
            if contents is not None and parts != contents:
                raise FormatError(f"it holds parts {parts:#x}, the frames before it {contents:#x}")
            contents = parts
            pos = walk(data, base + _FRAME.size, 3 * chains, end, notes["heads"])
            pos = walk(data, pos, 3 * (beads - chains), end, notes["bonds"])
            if parts & 1:
                pos = note_graph(data, pos, end, notes)
                if notes["graph"][-1][0] != topology.motifs:
                    raise FormatError("a frame's graph does not have the topology's motif count")
            if parts & 2:
                need(pos + 8, end)
                vq.append(_F64.unpack_from(data, pos)[0])
                pos = walk(data, pos + 8, 3 * beads, end, notes["vel"])
            if pos != end:
                raise FormatError(f"a frame payload has {end - pos} bytes left over")
        except FormatError as error:
            raise FormatError(f"frame {i}: {error}") from None
        steps.append(step)
        rows.append(row + [q])
    buf = np.frombuffer(data, np.uint8)
    count = len(chunks)
    rows = np.array(rows, np.float64).reshape(count, 8)
    first = unzigzag(block_arrays(buf, notes["heads"], count, 3 * chains)).reshape(count, 3, chains)
    steps_along = unzigzag(block_arrays(buf, notes["bonds"], count, 3 * (beads - chains)))
    if length:  # chains of one length: sum along the last axis of (frames, planes, chains, beads per chain)
        grid = np.concatenate((first[..., None], steps_along.reshape(count, 3, chains, length - 1)), axis=3)
        grid = np.cumsum(grid, axis=3, dtype=np.int64).reshape(count, 3, beads)
    else:
        grid = np.empty((count, 3, beads), np.int32)
        grid[:, :, heads] = first
        grid[:, :, bonds] = steps_along.reshape(count, 3, beads - chains)
        total = np.cumsum(grid, axis=2, dtype=np.int64)
        grid = total - (total - grid)[:, :, chain_start]  # sums along each chain, from its first bead
    if count and (grid.min() < -(1 << 31) or grid.max() >= 1 << 31):
        outside = (grid < -(1 << 31)) | (grid >= 1 << 31)
        f, _, bead = np.unravel_index(int(np.argmax(outside)), outside.shape)
        raise FormatError(f"frame {index[f]}: bead {bead} of a frame lands beyond the grid")
    out = dict(contents=contents, step=np.array(steps, np.uint64), time=rows[:, 0], box=rows[:, 1:7],
               quantum=rows[:, 7], positions=(grid * rows[:, 7, None, None]).transpose(0, 2, 1))
    if contents & 2:
        vq = np.array(vq, np.float64)
        velocity = unzigzag(block_arrays(buf, notes["vel"], count, 3 * beads)).reshape(count, 3, beads)
        out.update(velocity_quantum=vq, velocities=(velocity * vq[:, None, None]).transpose(0, 2, 1))
    if contents & 1:
        out["graphs"] = decode_graphs(buf, notes)
    return out


def read_frames(path, head, records, index):
    """Decode the FRAME records records[index] of a file opened with open_stream -> Trajectory."""
    topology = head.topology
    count, beads = index.size, topology.beads
    begin = topology.chain_begin.astype(np.int64)
    if count and np.any(begin[1:] == begin[:-1]):
        raise FormatError(f"{path}: a chain of the topology has no beads, so frames cannot be decoded")
    first = np.zeros(beads, bool)
    first[begin[:-1]] = True
    sizes = np.diff(begin)
    length = int(sizes[0]) if sizes.size and np.all(sizes == sizes[0]) else 0
    layout = (length, begin[:-1], np.flatnonzero(~first), np.repeat(begin[:-1], sizes))
    out = dict(step=np.empty(count, np.uint64), time=np.empty(count), box=np.empty((count, 6)),
               quantum=np.empty(count), positions=np.empty((count, beads, 3)), velocities=None,
               velocity_quantum=None, z=None, edges=None)
    contents = None
    per = max(1, BATCH // max(1, 6 * beads))
    with open(path, "rb") as f:
        for lo in range(0, count, per):
            sel = index[lo:lo + per].tolist()
            batch = _decode_frames([payload_of(f, records[i]) for i in sel], topology, layout, sel, contents)
            hi = lo + len(sel)
            if contents is None:
                contents = batch["contents"]
                if contents & 2:
                    out.update(velocities=np.empty((count, beads, 3)), velocity_quantum=np.empty(count))
                if contents & 1:
                    out.update(z=np.empty((count, topology.motifs), np.uint8), edges=[])
            for key in ("step", "time", "box", "quantum", "positions", "velocities", "velocity_quantum"):
                if out[key] is not None:
                    out[key][lo:hi] = batch[key]
            if contents & 1:
                out["z"][lo:hi] = [g.z for g in batch["graphs"]]
                out["edges"].extend(g.edges for g in batch["graphs"])
    return Trajectory(**stream_fields(path, head), frame_count=len(records), index=index, **out)


def read_traj(path, frames=None, verify=True):
    """The frames of a traj.mnm, or those `frames` selects: an index, a slice or a sequence of indices into
    the intact frames (negative ones count from the end). Only the selected payloads are decoded."""
    head = open_stream(path, verify, "traj")
    records = [r for r in head.scan.records if r.kind == FRAME]
    return read_frames(path, head, records, _select(len(records), frames))
