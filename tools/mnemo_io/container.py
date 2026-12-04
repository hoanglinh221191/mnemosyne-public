"""The record container of every .mnm file (docs/io_formats.md, "Record container"): 32-byte little-endian
headers, the stop rule of RecordReader, and the key=value text of FILE and SEGMENT records."""
from __future__ import annotations

import os
import struct
from typing import NamedTuple

import numpy as np

from .crc import crc32c, crc32c_many

KIND_NAMES = {1: "FILE", 2: "TOPOLOGY", 3: "SEGMENT", 4: "FRAME", 5: "GRAPH", 6: "EVENTS", 7: "ENERGY",
              8: "STATE", 9: "LISTS", 10: "STICKERS", 11: "TOTALS", 12: "STREAMS", 13: "END", 14: "IMPULSES"}
FILE, TOPOLOGY, SEGMENT, FRAME, GRAPH, EVENTS, ENERGY, STATE, LISTS, STICKERS, TOTALS, STREAMS, END, IMPULSES = (
    range(1, 15))
HEADER = struct.Struct("<4sHHQQII")  # magic, kind, codec, step, payload size, payload CRC, header CRC
U32 = struct.Struct("<I")


class FormatError(ValueError):
    """A file or payload that does not hold what docs/io_formats.md says."""


def need(stop, end):
    """Raise unless a read that ends at byte `stop` stays within a payload that ends at `end`."""
    if stop > end:
        raise FormatError("a record payload ends before its contents do")


class Record(NamedTuple):
    """One record header; the payload stays in the file."""
    kind: int
    step: int
    offset: int  # of the header in the file
    size: int    # payload bytes
    crc: int     # the payload CRC-32C the header stores

    @property
    def name(self):
        return KIND_NAMES.get(self.kind, "unknown")


class Scan(NamedTuple):
    records: list      # the intact records, in file order
    stop: str | None   # "byte N of NAME: why" when reading stopped before the end; None at a clean end
    valid_bytes: int   # where reading stopped
    file_bytes: int


def scan(path, verify=True):
    """The intact records of a file from its start, stopping at the first bad one as RecordReader does.
    verify=False leaves the payload CRCs unchecked; headers are always checked."""
    records, why, pos = [], None, 0
    with open(path, "rb") as f:
        size = os.fstat(f.fileno()).st_size
        while pos < size:
            if size - pos < 32:
                why = f"{size - pos} bytes left, too few for a record header (a cut tail)"
                break
            f.seek(pos)
            header = f.read(32)
            if len(header) < 32:
                why = "cannot read the record header"
                break
            magic, kind, codec, step, length, crc, header_crc = HEADER.unpack(header)
            if magic != b"MNMO":
                why = "no record starts here"
            elif crc32c(header[:28]) != header_crc:
                why = "the record header fails its CRC"
            elif codec != 0:
                why = f"the record uses payload codec {codec}, which this version cannot read"
            elif length > size - pos - 32:
                why = "the record runs past the end of the file (a cut tail)"
            if why:
                break
            records.append(Record(kind, step, pos, length, crc))
            pos += 32 + length
        if verify and records:
            bad = _first_bad_payload(f, records)
            if bad is not None:
                pos, why = records[bad].offset, f"the {records[bad].name} record fails its payload CRC"
                del records[bad:]
    stop = None if why is None else f"byte {pos} of {os.path.basename(path)}: {why}"
    return Scan(records, stop, pos, size)


def _first_bad_payload(f, records, batch=1 << 26):
    """Index of the first record whose payload fails its CRC, or None; reads about `batch` bytes at a time."""
    i = 0
    while i < len(records):
        j, start = i + 1, records[i].offset
        while j < len(records) and records[j].offset + 32 + records[j].size - start <= batch:
            j += 1
        group = records[i:j]
        buf = np.empty(group[-1].offset + 32 + group[-1].size - start, np.uint8)
        f.seek(start)
        if f.readinto(buf) != buf.size:
            raise OSError(f"{f.name} got shorter while it was read")
        crcs = crc32c_many(buf, [r.offset + 32 - start for r in group], [r.size for r in group])
        bad = np.flatnonzero(crcs != np.array([r.crc for r in group], np.uint32))
        if bad.size:
            return i + int(bad[0])
        i = j
    return None


def payload_of(f, record):
    """The payload of one record, read from an open file."""
    f.seek(record.offset + 32)
    data = f.read(record.size)
    if len(data) != record.size:
        raise OSError(f"{f.name} got shorter while it was read")
    return data


def read_payload(path, record):
    """The payload of one record, as bytes (its CRC is not checked here)."""
    with open(path, "rb") as f:
        return payload_of(f, record)


def parse_text(payload):
    """A FILE or SEGMENT payload: (key=value fields up to a line "[arg.in]", the text after that line)."""
    lines = bytes(payload).decode("utf-8", "replace").split("\n")
    fields = {}
    for k, line in enumerate(lines):
        if line == "[arg.in]":
            return fields, "\n".join(lines[k + 1:])
        key, equals, value = line.partition("=")
        if key and equals:
            fields.setdefault(key, value)  # the first one counts, as in field_value()
    return fields, ""


def parse_columns(text):
    """The FILE key "columns" of energy.mnm and stress.mnm, "name:type,..." with type u64 or f64
    -> [(name, type), ...]."""
    columns = []
    while text:
        item, _, text = text.partition(",")
        name, colon, kind = item.rpartition(":")
        if not colon or not name:
            raise FormatError(f"'{item}' is not a column name:type")
        if kind not in ("u64", "f64"):
            raise FormatError(f"column '{name}' has type '{kind}', not u64 or f64")
        columns.append((name, kind))
    return columns
