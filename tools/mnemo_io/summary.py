"""Any .mnm file: its role, the reader for that role, and a one-screen summary."""
from __future__ import annotations

import os
from collections import Counter

import numpy as np

from .checkpoint import read_checkpoint
from .container import FILE, FRAME, HEADER, FormatError, parse_text
from .energy import read_energy, read_stress
from .events import EVENT_KINDS, read_events
from .stream import open_stream
from .traj import read_frames, read_traj


def file_role(path):
    """The role (traj, events, energy, stress, checkpoint) in a file's first record, unchecked."""
    with open(path, "rb") as f:
        header = f.read(32)
        if len(header) < 32 or header[:4] != b"MNMO" or HEADER.unpack(header)[1] != FILE:
            raise FormatError(f"{path} does not start with a FILE record")
        return parse_text(f.read(min(HEADER.unpack(header)[4], 1 << 20)))[0].get("role", "")


def read(path, frames=None, verify=True):
    """read_traj, read_events, read_energy, read_stress or read_checkpoint, by the file's role."""
    role = file_role(path)
    if role == "traj":
        return read_traj(path, frames, verify)
    readers = {"events": read_events, "energy": read_energy, "stress": read_stress, "checkpoint": read_checkpoint}
    if role not in readers:
        raise FormatError(f"{path} has role '{role}', which this reader does not know")
    return readers[role](path, verify)


def _checkpoint_summary(path, verify):
    c = read_checkpoint(path, verify)
    g = c.graph()
    return "\n".join([
        f"{path}: checkpoint, mnemo {c.fields.get('mnemo', '?')}, kernel {c.fields.get('kernel', '?')}",
        f"  step {c.step}, time {c.time:.9g}; the run started at step {c.run_start_step} "
        f"(time {c.run_start_time:.9g})",
        f"  {c.topology.beads} beads in {c.topology.chains} chains, {c.topology.motifs} motifs "
        f"({int(c.z.sum())} O, {len(g.edges)} edges); box {c.box[0]:.9g} x {c.box[1]:.9g} x {c.box[2]:.9g}",
        f"  bath energy {c.bath_energy:.17g}, reaction energy {c.reaction_energy:.17g}",
        "  reactions: " + ", ".join(f"{value} {key}" for key, value in c.counts.items()),
        *(f"  {name}: {m.bytes} bytes, {m.records} records, last at step {m.last_step}"
          for name, m in c.streams.items()),
        *([] if c.impulse_steps is None else
          [f"  DPD impulses of the {c.impulse_steps} step(s) since the last stress row: trace of the virial "
           f"{float(np.trace(c.impulse_virial)):.17g}"])])


def summary(path, verify=True):
    """A one-screen description of a .mnm file."""
    role = file_role(path)
    if role == "checkpoint":
        return _checkpoint_summary(path, verify)
    if role == "traj":  # the first and the last frame only
        head = open_stream(path, verify, role)
        records = [r for r in head.scan.records if r.kind == FRAME]
        data = read_frames(path, head, records, np.array([0, len(records) - 1] if records else [], np.int64))
    elif role in ("events", "energy", "stress"):
        data = read(path, verify=verify)
    else:
        raise FormatError(f"{path} has role '{role}', which this reader does not know")
    t, kinds = data.topology, Counter(r.name for r in data.records)
    lines = [f"{path}: {role}, mnemo {data.fields.get('mnemo', '?')}, {os.path.getsize(path)} bytes, "
             f"{len(data.records)} records ({', '.join(f'{n} {k}' for k, n in kinds.items())})",
             f"  {data.stop or 'read to the end of the file'}",
             f"  {t.chains} chains, {t.beads} beads, {t.motifs} motifs; run start step "
             f"{data.fields.get('run_start_step', '?')}, time {data.fields.get('run_start_time', '?')}"
             + (f"; from {data.fields['origin']}" if "origin" in data.fields else "")]
    lines += [f"  segment at step {g.get('step')}: {g.get('reason')}, {g.get('kernel')}, {g.get('threads')} threads"
              for g in data.segments]
    if role == "traj" and data.frame_count:
        lines.append(f"  {data.frame_count} frames, step {data.step[0]}..{data.step[1]}, time {data.time[0]:.6g}.."
                     f"{data.time[1]:.6g}, q {data.quantum[1]:.3g}; velocities "
                     f"{'yes' if data.velocities is not None else 'no'}, graph {'yes' if data.z is not None else 'no'}")
        last = f"  last frame: box {data.box[1, 0]:.9g} x {data.box[1, 1]:.9g} x {data.box[1, 2]:.9g}"
        if data.z is not None:
            last += f"; {len(data.edges[1])} edges, {int(data.z[1].sum())} O motifs"
        lines.append(last)
    elif role == "traj":
        lines.append("  no frames")
    elif role == "events":
        events = data.events
        counts = np.bincount(events["kind"], minlength=4)
        span = f", step {events['step'][0]}..{events['step'][-1]}" if events.size else ""
        lines.append(f"  {events.size} events ({', '.join(f'{n} {k}' for k, n in zip(EVENT_KINDS, counts))}){span}")
        lines += [f"  GRAPH at step {g.step} before event {g.event_index}: {len(g.edges)} edges, {int(g.z.sum())} O"
                  for g in data.graphs]
    else:
        rows = len(next(iter(data.columns.values()))) if data.columns else 0
        lines.append(f"  {rows} rows of {len(data.columns)} columns: {', '.join(data.columns)}")
        for k in ([0, rows - 1] if rows else []):
            lines.append("  " + ", ".join(f"{name} {data[name][k]:.9g}" if data[name].dtype == np.float64
                                          else f"{name} {data[name][k]}" for name in list(data.columns)[:6]))
    return "\n".join(lines)
