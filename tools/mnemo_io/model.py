"""Chains and sticker graphs: the TOPOLOGY record, and the graph that frames and GRAPH records store."""
from __future__ import annotations

import struct
from dataclasses import dataclass
from typing import NamedTuple

import numpy as np

from .bitpack import PAD, block_values, segment_cumsum, walk
from .container import U32, FormatError, need


@dataclass
class Topology:
    """The TOPOLOGY record. Chain c owns beads chain_begin[c] <= i < chain_begin[c + 1]."""
    chains: int
    beads: int
    motifs: int
    chain_begin: np.ndarray    # (chains + 1,) uint32
    motif_first: np.ndarray    # (motifs,) uint32: first bead of each motif
    motif_last: np.ndarray     # last bead
    motif_sticker: np.ndarray  # sticker bead
    motif_chain: np.ndarray    # chain
    bead_motif: np.ndarray     # (beads,) int32: owning motif, -1 for a spacer bead


def decode_topology(payload):
    """A TOPOLOGY payload, with the checks of src/io/topology_codec.cpp."""
    payload = bytes(payload)
    need(12, len(payload))
    chains, beads, motifs = struct.unpack_from("<3I", payload)
    count = chains + 1 + 4 * motifs
    need(12 + 4 * count, len(payload))
    values = np.frombuffer(payload, "<u4", count, 12).astype(np.uint32)
    begin = values[:chains + 1]
    # Every chain needs a bead, as in the C++ (a frame stores one head per chain).
    if len(payload) != 12 + 4 * count or begin[0] != 0 or begin[-1] != beads or np.any(begin[1:] <= begin[:-1]):
        raise FormatError("the TOPOLOGY record's chains do not split its beads into non-empty chains")
    first, last, sticker, chain = values[chains + 1:].reshape(4, motifs)
    bad = (first > last) | (last >= beads) | (sticker < first) | (sticker > last) | (chain >= chains)
    if bad.any():
        raise FormatError(f"motif {int(np.argmax(bad))} of the TOPOLOGY record is out of range")
    size = last.astype(np.int64) - first + 1
    bead_motif = np.full(beads, -1, np.int32)
    offset = np.arange(int(size.sum())) - np.repeat(np.cumsum(size) - size, size)
    bead_motif[np.repeat(first.astype(np.int64), size) + offset] = np.repeat(np.arange(motifs, dtype=np.int32), size)
    return Topology(chains, beads, motifs, begin, first, last, sticker, chain, bead_motif)


class Graph(NamedTuple):
    """The sticker graph of a frame, a GRAPH record or a checkpoint."""
    z: np.ndarray      # (motifs,) uint8: 1 for an O motif, 0 for D
    edges: np.ndarray  # (edges, 2) uint32: a < b, sorted by (a, b)


def graph_notes():
    """Empty notes for note_graph: the blocks of a's gaps and of b, and (motifs, mask offset, edges)."""
    return {"gap": ([], [], []), "b": ([], [], []), "graph": []}


def note_graph(data, pos, end, notes):
    """Note the graph at byte pos: u32 motifs, the O bitmask, u32 edges, packed gaps of a, packed b."""
    need(pos + 4, end)
    motifs = U32.unpack_from(data, pos)[0]
    mask = pos + 4
    pos = mask + (motifs + 7) // 8
    need(pos + 4, end)
    edges = U32.unpack_from(data, pos)[0]
    if edges > motifs:
        raise FormatError(f"a graph of {motifs} motifs cannot hold {edges} edges of valence two")
    pos = walk(data, pos + 4, edges, end, notes["gap"])
    pos = walk(data, pos, edges, end, notes["b"])
    notes["graph"].append((motifs, mask, edges))
    return pos


def decode_graphs(buf, notes):
    """The graphs noted by note_graph, checked as decode_graph() in src/io/graph_codec.cpp does."""
    if not notes["graph"]:
        return []
    motifs, _, edges = (np.array(column, np.int64) for column in zip(*notes["graph"]))
    gap = block_values(buf, notes["gap"])
    b = block_values(buf, notes["b"]).astype(np.uint64)
    a = segment_cumsum(gap, edges)
    first = np.cumsum(edges) - edges
    lead = np.zeros(a.size, bool)
    lead[first[edges > 0]] = True
    previous = np.concatenate((np.zeros(1, np.uint64), b[:-1]))
    bad = (a >= b) | (b >= np.repeat(motifs, edges).astype(np.uint64)) | (~lead & (gap == 0) & (b <= previous))
    if bad.any():
        k = int(np.argmax(bad))
        g = int(np.searchsorted(first, k, "right")) - 1
        raise FormatError(f"edge {k - first[g]} of a stored graph is out of range or out of order")
    pairs = np.stack([a.astype(np.uint32), b.astype(np.uint32)], axis=1)
    return [Graph(np.unpackbits(buf[mask:mask + (m + 7) // 8], bitorder="little")[:m], pairs[lo:lo + e])
            for (m, mask, e), lo in zip(notes["graph"], first.tolist())]


def decode_graph(payload):
    """A GRAPH record's payload -> Graph."""
    payload, notes = bytes(payload), graph_notes()
    end = note_graph(payload, 0, len(payload), notes)
    if end != len(payload):
        raise FormatError(f"a GRAPH payload has {len(payload) - end} bytes left over")
    return decode_graphs(np.frombuffer(payload + PAD, np.uint8), notes)[0]
