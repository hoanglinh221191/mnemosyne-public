"""Remove bonds from a slab at the end of a pulse, and write the pairs for -forbid-links and -only-links.

    python3 -B change_bonds.py KIND AGED.mnm RELEASE.mnm OUT.mnm PAIRS.mnm      (needs numpy, scipy and tools/mnemo_io)

AGED     checkpoint of the aged slab before the pulse
RELEASE  checkpoint of the end of the pulse
OUT      RELEASE with fewer bonds; positions and velocities are never touched
PAIRS    a checkpoint whose bonds are the pairs of the rule (not written for 'all')

An ordered motif is in state O and in a strand of at least four O motifs joined by bonds. Former pairs are the bonded O-O
pairs of ordered motifs in AGED. Pairs whose motifs are both ordered in RELEASE are left alone by 'former' and 'other'.

KIND  all     no bond is left and every motif is in state D
      former  the bonds of former pairs are removed; PAIRS holds the former pairs, for -forbid-links
      other   as many pairs of the same motifs with their nearest neighbours that were not former partners lose their
              bonds; PAIRS holds them, for -forbid-links
      only    the bonds of formerly ordered motifs with motifs that were not their partners are removed; PAIRS holds the
              former pairs, for -only-links
"""
import os
import struct
import sys
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "tools"))
from mnemo_io.checkpoint import read_checkpoint  # noqa: E402
from mnemo_io.container import STICKERS, read_payload, scan  # noqa: E402
from mnemo_io.crc import crc32c, crc32c_many  # noqa: E402

NO_PARTNER = 0xFFFFFFFF
NEIGHBOUR = 2.5  # sigma: how far 'other' looks for neighbours


def bonds_of(checkpoint):
    a = np.repeat(np.arange(len(checkpoint.z)), 2)
    b = checkpoint.partners.reshape(-1)
    keep = b > a  # each bond once; NO_PARTNER is cut below
    pairs = np.stack([a[keep], b[keep]], 1).astype(np.int64)
    return pairs[pairs[:, 1] < len(checkpoint.z)]


def ordered(z, bonds, n):
    e = bonds[(z[bonds] == 1).all(1)]
    label = connected_components(coo_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(n, n)), directed=False)[1]
    return (z == 1) & (np.bincount(label[z == 1], minlength=n)[label] >= 4)


def key(pairs, n):
    return pairs.min(1) * n + pairs.max(1) if len(pairs) else np.zeros(0, np.int64)


def write(source, out, z, bonds):
    """`source` with other motif states and bonds; every other record byte for byte."""
    n = len(z)
    partners = np.full((n, 2), NO_PARTNER, np.uint32)
    degree = np.zeros(n, int)
    for a, b in bonds[np.lexsort((bonds[:, 1], bonds[:, 0]))].tolist():
        for i, j in ((a, b), (b, a)):
            if degree[i] == 2:
                raise SystemExit(f"motif {i} would have three partners")
            partners[i, degree[i]] = j
            degree[i] += 1
    partners.sort(axis=1)
    stickers = struct.pack("<I", n) + z.astype(np.uint8).tobytes() + partners.astype("<u4").tobytes()
    records = scan(source)
    if records.stop:
        raise SystemExit(f"{source}: {records.stop}")
    part = Path(f"{out}.part")
    with open(part, "wb") as f:
        for r in records.records:
            data = stickers if r.kind == STICKERS else read_payload(source, r)
            crc = int(crc32c_many(np.frombuffer(data, np.uint8), [0], [len(data)])[0]) if len(data) else 0
            head = struct.pack("<4sHHQQI", b"MNMO", r.kind, 0, r.step, len(data), crc)
            f.write(head + struct.pack("<I", crc32c(head)) + data)
    back = read_checkpoint(part)
    if not (np.array_equal(np.sort(key(bonds_of(back), n)), np.sort(key(bonds, n))) and np.array_equal(back.z, z)):
        raise SystemExit("the file written does not read back")
    os.replace(part, out)


def other_pairs(x, box, former, still, n):
    """As many pairs as there are former ones, never a former one, the nearest first. A motif takes as many as it has
    former pairs; what is then missing goes to pairs with one such motif."""
    x = np.mod(x, box) % box
    near = cKDTree(x, boxsize=box).query_pairs(NEIGHBOUR, output_type="ndarray").astype(np.int64)
    near = near[~np.isin(key(near, n), key(former, n)) & ~still[near].all(1)]
    d = x[near[:, 0]] - x[near[:, 1]]
    d -= box * np.rint(d / box)
    near = near[np.argsort((d ** 2).sum(1), kind="stable")]
    wanted = np.bincount(former.ravel(), minlength=n)
    degree = np.zeros(n, int)
    taken = {}
    for both in (True, False):
        for a, b in near.tolist():
            if len(taken) == len(former):
                break
            if (a, b) in taken or degree[a] == 2 or degree[b] == 2:
                continue
            room = degree[a] < wanted[a], degree[b] < wanted[b]
            if all(room) if both else any(room):
                taken[a, b] = True
                degree[a] += 1
                degree[b] += 1
    return np.array(list(taken), np.int64).reshape(-1, 2)


def main(kind, aged_path, release_path, out, pairs_path):
    aged, release = read_checkpoint(aged_path), read_checkpoint(release_path)
    n = len(release.z)
    if aged.topology.motifs != n:
        raise SystemExit("the two checkpoints hold different systems")
    aged_bonds, bonds = bonds_of(aged), bonds_of(release)
    before, still = ordered(aged.z, aged_bonds, n), ordered(release.z, bonds, n)
    former = aged_bonds[before[aged_bonds].all(1) & (aged.z[aged_bonds] == 1).all(1)]
    states = release.z.copy()
    if kind == "all":
        pairs, left, states = None, bonds[:0], np.zeros_like(states)
    elif kind == "only":
        pairs = former
        left = bonds[~before[bonds].any(1) | np.isin(key(bonds, n), key(former, n))]
    else:
        pairs = former[~still[former].all(1)]
        if kind == "other":
            x = release.positions[np.asarray(release.topology.motif_sticker).astype(int)]
            pairs = other_pairs(x, release.box, pairs, still, n)
        left = bonds[~np.isin(key(bonds, n), key(pairs, n))]
    write(release_path, out, states, left)
    if pairs is not None:
        write(release_path, pairs_path, release.z, pairs)
    print(f"{kind}: {len(former)} former pairs, {len(bonds)} bonds before and {len(left)} after, "
          f"{0 if pairs is None else len(pairs)} pairs in the rule")


if __name__ == "__main__":
    if len(sys.argv) != 6 or sys.argv[1] not in ("all", "former", "other", "only"):
        sys.exit(__doc__)
    main(*sys.argv[1:])
