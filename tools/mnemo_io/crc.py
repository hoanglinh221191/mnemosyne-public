"""CRC-32C (Castagnoli, as iSCSI and ext4 use it): in pure Python for record headers, and in numpy for
payloads, where many lanes advance eight bytes per step together."""
import numpy as np

_LANE = 2048  # bytes per lane of crc32c_many, a multiple of 8


def _byte_table():
    table = []
    for byte in range(256):
        crc = byte
        for _ in range(8):
            crc = (crc >> 1) ^ 0x82F63B78 if crc & 1 else crc >> 1
        table.append(crc)
    return table


_TABLE = _byte_table()
_SLICES = None


def crc32c(data, crc=0):
    """CRC-32C (Castagnoli) of a bytes-like object, in pure Python: crc32c(b"123456789") == 0xE3069283."""
    crc ^= 0xFFFFFFFF
    for byte in bytes(data):
        crc = _TABLE[(crc ^ byte) & 0xFF] ^ (crc >> 8)
    return crc ^ 0xFFFFFFFF


def _slices():
    """Four 16-bit tables for eight bytes per step, the byte table, and four 8-bit tables of the linear map
    that carries a CRC state over _LANE zero bytes."""
    global _SLICES
    if _SLICES is None:
        t = [np.array(_TABLE, np.uint64)]
        for _ in range(7):
            t.append((t[-1] >> 8) ^ t[0][t[-1] & 0xFF])
        h = np.arange(1 << 16)
        u = [t[7 - 2 * k][h & 0xFF] ^ t[6 - 2 * k][h >> 8] for k in range(4)]
        v = np.uint64(1) << np.arange(32, dtype=np.uint64)  # the 32 basis states
        for _ in range(_LANE // 8):
            v = u[0][v & 0xFFFF] ^ u[1][v >> 16]
        bits = (np.arange(256)[:, None] >> np.arange(8)) & 1
        z = [np.bitwise_xor.reduce(np.where(bits == 1, v[8 * k:8 * k + 8], np.uint64(0)), axis=1) for k in range(4)]
        _SLICES = u, t[0], z
    return _SLICES


def crc32c_many(buf, starts, sizes):
    """CRC-32C of the ranges buf[s:s + n] of a uint8 array, in numpy. A range is cut into lanes of _LANE
    bytes, its first lane taking the odd length; all lanes advance together eight bytes per step, then the
    lanes of a range are joined: crc(A + B) = (state after A carried over len(B) zero bytes) ^ crc0(B)."""
    (u0, u1, u2, u3), t0, (z0, z1, z2, z3) = _slices()
    buf = buf if isinstance(buf, np.ndarray) else np.frombuffer(buf, np.uint8)
    starts, sizes = np.asarray(starts, np.int64), np.asarray(sizes, np.int64)
    lanes = np.maximum(1, -(-sizes // _LANE))
    head = sizes - (lanes - 1) * _LANE
    first = np.cumsum(lanes) - lanes
    owner = np.repeat(np.arange(sizes.size), lanes)
    rank = np.arange(int(lanes.sum())) - first[owner]
    length = np.where(rank == 0, head[owner], _LANE)
    order = np.argsort(-(length // 8), kind="stable")  # lanes with more steps first: the active ones lead
    length = length[order]
    pos = (starts[owner] + np.where(rank == 0, 0, head[owner] + (rank - 1) * _LANE))[order]
    state = np.where(rank == 0, np.uint64(0xFFFFFFFF), np.uint64(0))[order]
    words = length // 8
    if words.size and words[0] > 0:
        window = np.ndarray((buf.size - 7,), "<u8", buf, 0, (1,))  # the 8 bytes from every offset
        for active in np.searchsorted(-words, -np.arange(words[0]), "left").tolist():
            x = window[pos[:active]] ^ state[:active]
            state[:active] = u0[x & 0xFFFF] ^ u1[(x >> 16) & 0xFFFF] ^ u2[(x >> 32) & 0xFFFF] ^ u3[x >> 48]
            pos[:active] += 8
    for k in range(7):  # the last 1-7 bytes of a lane
        lane = np.flatnonzero(length % 8 > k)
        if lane.size == 0:
            break
        s = state[lane]
        state[lane] = t0[(s ^ buf[pos[lane] + k]) & 0xFF] ^ (s >> 8)
    lane_state = np.empty_like(state)
    lane_state[order] = state
    crc = lane_state[first]
    for k in range(1, int(lanes.max(initial=1))):
        r = np.flatnonzero(lanes > k)
        s = crc[r]
        crc[r] = z0[s & 0xFF] ^ z1[(s >> 8) & 0xFF] ^ z2[(s >> 16) & 0xFF] ^ z3[s >> 24] ^ lane_state[first[r] + k]
    return (crc ^ 0xFFFFFFFF).astype(np.uint32)
