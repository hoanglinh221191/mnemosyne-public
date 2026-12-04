"""energy.mnm and stress.mnm: rows stored column after column in blocks (docs/io_formats.md, "energy.mnm" and
"stress.mnm")."""
from __future__ import annotations

import struct
from dataclasses import dataclass

import numpy as np

from .container import ENERGY, FormatError, need, parse_columns, payload_of
from .stream import Stream, open_stream, stream_fields

COMPONENTS = ("xx", "yy", "zz", "xy", "xz", "yz")
STRESS_PARTS = ("p", "kinetic", "wca", "fene", "bend", "sticker", "dpd")  # p: the total


@dataclass(kw_only=True, repr=False)
class Energy(Stream):
    """Energy rows: columns by name, u64 columns as uint64 and f64 columns as float64."""
    columns: dict

    def __getitem__(self, name):
        return self.columns[name]


@dataclass(kw_only=True, repr=False)
class Stress(Energy):
    """Pressure-tensor rows: P = -sigma (positive in compression) and its parts, per volume, by column name."""

    @property
    def volume(self):
        return float(self.fields["volume"])

    @property
    def kt(self):
        return float(self.fields["kt"])

    def tensor(self, part="p"):
        """(rows, 3, 3) symmetric tensors of one part: p (the total), kinetic, wca, fene, bend, sticker or dpd."""
        if part not in STRESS_PARTS:
            raise KeyError(f"no stress part {part!r}; the parts are {', '.join(STRESS_PARTS)}")
        xx, yy, zz, xy, xz, yz = (self.columns[f"{part}_{c}"] for c in COMPONENTS)
        return np.stack([np.stack([xx, xy, xz], -1), np.stack([xy, yy, yz], -1), np.stack([xz, yz, zz], -1)], -2)


def _read_rows(path, verify, role):
    """The FILE head and the column table of an energy.mnm or a stress.mnm."""
    head = open_stream(path, verify, role)
    names = parse_columns(head.fields.get("columns", ""))
    blocks = []
    with open(path, "rb") as f:
        for record in head.scan.records:
            if record.kind != ENERGY:
                continue
            chunk = payload_of(f, record)
            need(8, len(chunk))
            rows, columns = struct.unpack_from("<II", chunk)
            if columns == 0 or len(chunk) - 8 != rows * columns * 8:
                raise FormatError(f"an energy block of {rows} x {columns} values holds {len(chunk) - 8} bytes")
            if columns != len(names):
                raise FormatError(f"an energy block has {columns} columns, the file {len(names)}")
            blocks.append(np.frombuffer(chunk, "<u8", rows * columns, 8).reshape(columns, rows))
    table = np.concatenate(blocks, axis=1) if blocks else np.zeros((len(names), 0), np.uint64)
    columns = {name: (table[k].astype(np.uint64) if kind == "u64" else table[k].view("<f8").astype(np.float64))
               for k, (name, kind) in enumerate(names)}
    return head, columns


def read_energy(path, verify=True):
    """An energy.mnm: column name -> array over all rows."""
    head, columns = _read_rows(path, verify, "energy")
    return Energy(**stream_fields(path, head), columns=columns)


def read_stress(path, verify=True):
    """A stress.mnm: column name -> array over all rows, and tensor(part) as (rows, 3, 3)."""
    head, columns = _read_rows(path, verify, "stress")
    return Stress(**stream_fields(path, head), columns=columns)
