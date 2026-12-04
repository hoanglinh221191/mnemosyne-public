"""checkpoint.mnm: the full state of a run at one step, at full precision (docs/io_formats.md, "Checkpoint")."""
from __future__ import annotations

import struct
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from .container import (END, FILE, IMPULSES, KIND_NAMES, LISTS, STATE, STICKERS, STREAMS, TOPOLOGY, TOTALS, U32,
                        FormatError, need, payload_of)
from .model import Graph, Topology, decode_topology
from .stream import open_stream

NO_MOTIF = 0xFFFFFFFF  # an empty partner slot as a checkpoint stores it


class StreamMark(NamedTuple):
    """Where a stream stood at the checkpoint."""
    bytes: int
    records: int
    last_step: int
    last_offset: int  # of the header of its last record


@dataclass(kw_only=True, repr=False)
class Checkpoint:
    """A checkpoint: the full state of a run at one step, at full precision."""
    path: str
    fields: dict             # FILE keys: format, version, role, mnemo, kernel
    arg_in: str
    topology: Topology
    step: int
    time: float
    run_start_step: int
    run_start_time: float
    box: np.ndarray          # (3,) lx, ly, lz
    positions: np.ndarray    # (beads, 3) float64
    velocities: np.ndarray   # (beads, 3)
    forces: np.ndarray       # (beads, 3)
    list_box: np.ndarray     # (3,) box of the last neighbour-list build
    list_positions: np.ndarray  # (beads, 3) positions of that build
    z: np.ndarray            # (motifs,) uint8: 1 for O
    partners: np.ndarray     # (motifs, 2) int64: sorted partner slots, -1 when empty
    bath_energy: float
    reaction_energy: float
    counts: dict             # links, unlinks, to_o, to_d, refused
    streams: dict            # file name -> StreamMark
    impulse_steps: int | None = None          # with stress output: steps since the last stress row
    impulse_virial: np.ndarray | None = None  # (3, 3): their DPD impulses, sum of r_ij (x) dp_ij

    def __repr__(self):
        return f"<Checkpoint {self.path}: step {self.step}, {self.topology.beads} beads>"

    def graph(self):
        """The sticker graph as frames store it."""
        a = np.repeat(np.arange(self.z.size, dtype=np.int64), 2)
        b = self.partners.reshape(-1)
        keep = b > a
        return Graph(self.z, np.stack([a[keep], b[keep]], axis=1).astype(np.uint32))


def _planes(payload, pos, beads, planes, record):
    need(pos + 8 * planes * beads, len(payload))
    if len(payload) != pos + 8 * planes * beads:
        raise FormatError(f"a checkpoint's {record} record has {len(payload) - pos - 8 * planes * beads} bytes "
                          "left over")
    values = np.frombuffer(payload, "<f8", planes * beads, pos).reshape(planes, beads)
    return [values[k:k + 3].T.astype(np.float64, order="C") for k in range(0, planes, 3)]


def _box(payload, pos):
    need(pos + 24, len(payload))
    box = np.array(struct.unpack_from("<3d", payload, pos))
    if not np.all(box > 0.0):
        raise FormatError("a checkpoint holds a box with an edge that is not positive")
    return box


def _partners_fit(z, slots):
    """Per motif: state 0 or 1, and partner slots that are sorted, mutual, in range, not itself, empty last."""
    a = np.arange(z.size)
    filled = slots != NO_MOTIF
    valid = ~filled | ((slots < z.size) & (slots != a[:, None]))
    partner = np.where(filled & valid, slots, 0)
    mutual = ~filled | (slots[partner, 0] == a[:, None]) | (slots[partner, 1] == a[:, None])
    ordered = (slots[:, 0] < slots[:, 1]) | ~filled.any(axis=1)  # sorted, no repeat, an empty slot last
    return (z <= 1) & valid.all(axis=1) & mutual.all(axis=1) & ordered


def read_checkpoint(path, verify=True):
    """A checkpoint.mnm, with the checks of read_checkpoint(); an incomplete one raises FormatError."""
    head = open_stream(path, verify, "checkpoint")
    records = head.scan.records
    # A run with stress output puts IMPULSES between STREAMS and END.
    order = (FILE, TOPOLOGY, STATE, LISTS, STICKERS, TOTALS, STREAMS)
    order += (IMPULSES, END) if len(records) > 7 and records[7].kind == IMPULSES else (END,)
    for k, kind in enumerate(order):
        if k >= len(records):
            why = head.scan.stop or f"it ends before its {KIND_NAMES[kind]} record"
            raise FormatError(f"{path} is incomplete: {why}")
        if records[k].kind != kind:
            raise FormatError(f"{path}: a {records[k].name} record where the {KIND_NAMES[kind]} record belongs")
    with open(path, "rb") as f:
        _, topology, state, lists, stickers, totals, streams, *impulses, end = (
            payload_of(f, r) for r in records[:len(order)])
    try:
        topology = decode_topology(topology)  # the payload becomes the Topology
        need(60, len(state))
        step, time, start_step, start_time = struct.unpack_from("<QdQd", state)
        box = _box(state, 32)
        beads = U32.unpack_from(state, 56)[0]
        positions, velocities, forces = _planes(state, 60, beads, 9, "STATE")
        list_box = _box(lists, 0)
        need(28, len(lists))
        (list_positions,) = _planes(lists, 28, U32.unpack_from(lists, 24)[0], 3, "LISTS")
        need(4, len(stickers))
        motifs = U32.unpack_from(stickers, 0)[0]
        need(4 + 9 * motifs, len(stickers))
        if len(stickers) != 4 + 9 * motifs:
            raise FormatError(f"a checkpoint's STICKERS record has {len(stickers) - 4 - 9 * motifs} bytes left over")
        z = np.frombuffer(stickers, np.uint8, motifs, 4).copy()
        slots = np.frombuffer(stickers, "<u4", 2 * motifs, 4 + motifs).reshape(motifs, 2).astype(np.int64)
        fit = _partners_fit(z, slots)
        if not fit.all():
            raise FormatError(f"motif {int(np.argmin(fit))} of a checkpoint has partners or a state that do not fit")
        if len(totals) != 56:
            raise FormatError("a checkpoint's TOTALS record is not 56 bytes")
        bath, reaction, *counts = struct.unpack("<dd5Q", totals)
        need(4, len(streams))
        marks, pos = {}, 4
        for _ in range(U32.unpack_from(streams, 0)[0]):
            need(pos + 4, len(streams))
            length = U32.unpack_from(streams, pos)[0]
            need(pos + 4 + length + 32, len(streams))
            name = streams[pos + 4:pos + 4 + length].decode("utf-8", "replace")
            marks[name] = StreamMark(*struct.unpack_from("<4Q", streams, pos + 4 + length))
            pos += 4 + length + 32
        if pos != len(streams) or end:
            raise FormatError("a checkpoint's STREAMS or END record has bytes left over")
        impulse_steps = impulse_virial = None
        if impulses:
            if len(impulses[0]) != 80:
                raise FormatError("a checkpoint's IMPULSES record is not 80 bytes")
            impulse_steps = struct.unpack_from("<Q", impulses[0])[0]
            impulse_virial = np.frombuffer(impulses[0], "<f8", 9, 8).reshape(3, 3).astype(np.float64)
    except FormatError as error:
        raise FormatError(f"{path}: {error}") from None
    if beads != topology.beads or list_positions.shape[0] != beads or motifs != topology.motifs:
        raise FormatError(f"{path}: its state, lists and stickers do not fit its topology")
    return Checkpoint(path=str(path), fields=head.fields, arg_in=head.arg_in, topology=topology, step=step,
                      time=time, run_start_step=start_step, run_start_time=start_time, box=box, positions=positions,
                      velocities=velocities, forces=forces, list_box=list_box, list_positions=list_positions, z=z,
                      partners=np.where(slots == NO_MOTIF, -1, slots), bath_energy=bath, reaction_energy=reaction,
                      counts=dict(zip(("links", "unlinks", "to_o", "to_d", "refused"), counts)), streams=marks,
                      impulse_steps=impulse_steps, impulse_virial=impulse_virial)
