"""events.mnm: every accepted reaction in the order applied, and the GRAPH snapshot at each segment start
(docs/io_formats.md, "events.mnm")."""
from __future__ import annotations

import struct
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from .bitpack import BATCH, BLOCK, PAD, block_values, segment_cumsum, walk
from .container import EVENTS, GRAPH, U32, FormatError, need, payload_of
from .model import decode_graph
from .stream import Stream, open_stream, stream_fields

EVENT_KINDS = ("link", "unlink", "to_o", "to_d")  # event kind codes 0-3
EVENT_DTYPE = np.dtype([("step", "<u8"), ("kind", "u1"), ("a", "<i8"), ("b", "<i8")])


class Snapshot(NamedTuple):
    """A GRAPH record of events.mnm: the graph at the start of a segment."""
    step: int         # the record's step
    event_index: int  # events before it in the file; replay applies events[event_index:] to it
    z: np.ndarray
    edges: np.ndarray


@dataclass(kw_only=True, repr=False)
class Events(Stream):
    """Every accepted reaction in the order applied, and the GRAPH snapshots."""
    events: np.ndarray  # EVENT_DTYPE: step, kind (EVENT_KINDS), a, b (-1 for a switch)
    graphs: list        # Snapshot per GRAPH record


def _decode_events(chunks):
    """EVENTS payloads -> one EVENT_DTYPE array, with the checks of decode_events()."""
    data = b"".join(chunks) + PAD
    notes = [([], [], []) for _ in range(4)]  # step gaps, kinds, a, b + 1
    first_steps, counts = [], []
    end = 0
    for chunk in chunks:
        base, end = end, end + len(chunk)
        need(base + 12, end)
        first_step, count = struct.unpack_from("<QI", data, base)
        if count > (len(chunk) - 12) * BLOCK:
            raise FormatError(f"an events payload of {len(chunk)} bytes cannot hold {count} events")
        pos = base + 12
        for column in notes:
            pos = walk(data, pos, count, end, column)
        if pos != end:
            raise FormatError(f"an events payload has {end - pos} bytes left over")
        first_steps.append(first_step)
        counts.append(count)
    buf = np.frombuffer(data, np.uint8)
    gap, kind, a, b = (block_values(buf, column) for column in notes)
    bad = (kind > 3) | ((kind >= 2) != (b == 0))
    if bad.any():
        k = int(np.argmax(bad))
        block_start = (np.cumsum(counts) - counts)[np.searchsorted(np.cumsum(counts), k, "right")]
        what = f"has kind {kind[k]}" if kind[k] > 3 else "has a partner that does not fit its kind"
        raise FormatError(f"event {k - block_start} of a block {what}")
    events = np.empty(gap.size, EVENT_DTYPE)
    events["step"] = np.repeat(np.array(first_steps, np.uint64), counts) + segment_cumsum(gap, counts)
    events["kind"] = kind
    events["a"] = a
    events["b"] = b.astype(np.int64) - 1
    return events


def read_events(path, verify=True):
    """An events.mnm: the events in file order and the GRAPH snapshots between them."""
    head = open_stream(path, verify, "events")
    groups, chunks, held, graphs, before = [], [], 0, [], 0
    with open(path, "rb") as f:
        for record in head.scan.records:
            if record.kind == EVENTS:
                chunk = payload_of(f, record)
                count = U32.unpack_from(chunk, 8)[0] if len(chunk) >= 12 else 0
                chunks.append(chunk)
                held += count
                before += count
                if held * 4 >= BATCH:
                    groups.append(_decode_events(chunks))
                    chunks, held = [], 0
            elif record.kind == GRAPH:
                graph = decode_graph(payload_of(f, record))
                graphs.append(Snapshot(record.step, before, graph.z, graph.edges))
    groups.append(_decode_events(chunks))
    return Events(**stream_fields(path, head), events=np.concatenate(groups), graphs=graphs)
