"""Read MNEMOSYNE output files (.mnm) with the Python standard library and numpy.

The format is docs/io_formats.md; the C++ readers are in src/io. A file is a sequence of records, each a
32-byte little-endian header and a payload. Reading goes forward from the start and stops at the first
record whose magic, header CRC, codec, size or payload CRC fails, as RecordReader does: `stop` then names
the byte and the reason, and everything before that record is returned.

    import mnemo_io as mr
    traj = mr.read_traj("run/traj.mnm", frames=slice(0, None, 10))
    traj.positions                               # (frames, beads, 3) float64, as `mnemo -export` writes
    events = mr.read_events("run/events.mnm")    # events.events["step"], ["kind"], ["a"], ["b"]
    energy = mr.read_energy("run/energy.mnm")    # energy["temperature"]
    stress = mr.read_stress("run/stress.mnm")    # stress["pressure"], stress.tensor("p"): (rows, 3, 3) of P = -sigma
    state = mr.read_checkpoint("run/checkpoint.mnm")

Payload CRCs: verify=True, the default, checks the CRC-32C of every payload in the file before anything is
decoded. The CRC runs in numpy, eight bytes per step over many lanes at once. verify=False checks the record
headers only, like RecordReader::next(skip_payload): then only the selected frames' payloads are read.

Modules: crc (CRC-32C), container (records, the stop rule, FILE text), bitpack (packed blocks), model
(topology, graphs), stream (the FILE, TOPOLOGY and SEGMENT head), traj, events, energy (energy and stress rows),
checkpoint, summary. tools/mnemo_read.py prints a summary of files on the command line.
"""
from .bitpack import unpack
from .checkpoint import NO_MOTIF, Checkpoint, StreamMark, read_checkpoint
from .container import (END, ENERGY, EVENTS, FILE, FRAME, GRAPH, IMPULSES, KIND_NAMES, LISTS, SEGMENT, STATE,
                        STICKERS, STREAMS, TOPOLOGY, TOTALS, FormatError, Record, Scan, parse_columns, parse_text,
                        read_payload, scan)
from .crc import crc32c, crc32c_many
from .energy import STRESS_PARTS, Energy, Stress, read_energy, read_stress
from .events import EVENT_DTYPE, EVENT_KINDS, Events, Snapshot, read_events
from .model import Graph, Topology, decode_graph, decode_topology
from .stream import Stream
from .summary import file_role, read, summary
from .traj import Trajectory, read_traj

__all__ = [
    "read", "read_traj", "read_events", "read_energy", "read_stress", "read_checkpoint", "summary", "file_role",
    "scan", "read_payload", "parse_text", "parse_columns", "decode_topology", "decode_graph", "unpack",
    "crc32c", "crc32c_many", "FormatError",
    "Record", "Scan", "Stream", "Trajectory", "Events", "Snapshot", "Energy", "Stress", "Checkpoint", "StreamMark",
    "Topology", "Graph",
    "KIND_NAMES", "FILE", "TOPOLOGY", "SEGMENT", "FRAME", "GRAPH", "EVENTS", "ENERGY", "STATE", "LISTS",
    "STICKERS", "TOTALS", "STREAMS", "END", "IMPULSES", "EVENT_KINDS", "EVENT_DTYPE", "NO_MOTIF", "STRESS_PARTS",
]
