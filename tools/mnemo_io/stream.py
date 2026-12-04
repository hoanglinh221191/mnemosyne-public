"""What traj.mnm, events.mnm, energy.mnm and stress.mnm share: the FILE, TOPOLOGY and SEGMENT records."""
from __future__ import annotations

from dataclasses import dataclass
from typing import NamedTuple

from .container import FILE, SEGMENT, TOPOLOGY, FormatError, Scan, parse_text, payload_of, scan
from .model import Topology, decode_topology


@dataclass(kw_only=True, repr=False)
class Stream:
    """What traj.mnm, events.mnm, energy.mnm and stress.mnm hold besides their data."""
    path: str
    fields: dict      # the FILE record's key=value lines
    arg_in: str       # the effective arg.in after its [arg.in] line
    topology: Topology
    segments: list    # per SEGMENT record: its fields (step, time, reason, kernel, threads, mnemo) and offset
    records: list     # the intact records (Record), in file order
    stop: str | None  # "byte N of NAME: why" when reading stopped before the end of the file

    def __repr__(self):
        stop = "" if self.stop is None else f"; stopped at {self.stop}"
        return f"<{type(self).__name__} {self.path}: {len(self.records)} records{stop}>"


class Head(NamedTuple):
    scan: Scan
    fields: dict
    arg_in: str
    topology: Topology
    segments: list


def open_stream(path, verify, role):
    """Scan a file and read its FILE, TOPOLOGY and SEGMENT records (a checkpoint's FILE only)."""
    s = scan(path, verify)
    with open(path, "rb") as f:
        if not s.records or s.records[0].kind != FILE:
            raise FormatError(f"{path} does not start with a FILE record" + (f": {s.stop}" if s.stop else ""))
        fields, arg_in = parse_text(payload_of(f, s.records[0]))
        if fields.get("format") != "mnemo":
            raise FormatError(f"{path} is not a MNEMOSYNE file")
        if fields.get("version") != "1":
            raise FormatError(f"{path} has format version {fields.get('version', '')}; this reader reads version 1")
        if role is not None and fields.get("role") != role:
            raise FormatError(f"{path} has role '{fields.get('role', '')}', not {role}")
        if role != "checkpoint" and (len(s.records) < 2 or s.records[1].kind != TOPOLOGY):
            raise FormatError(f"{path} has no TOPOLOGY record after its FILE record")
        topology = decode_topology(payload_of(f, s.records[1])) if role != "checkpoint" else None
        segments = [dict(parse_text(payload_of(f, r))[0], offset=r.offset) for r in s.records if r.kind == SEGMENT]
    return Head(s, fields, arg_in, topology, segments)


def stream_fields(path, head):
    """The Stream fields of a file opened with open_stream."""
    return dict(path=str(path), fields=head.fields, arg_in=head.arg_in, topology=head.topology,
                segments=head.segments, records=head.scan.records, stop=head.scan.stop)
