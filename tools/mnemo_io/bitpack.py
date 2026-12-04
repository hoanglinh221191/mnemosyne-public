"""Bit-packed values (docs/io_formats.md, "Packing"): blocks of 128, each one byte w (0-32) and its values at w
bits each, low bits first. Python walks the block layout; numpy decodes the values."""
import numpy as np

from .container import FormatError, need

BLOCK = 128       # values per block
BATCH = 1 << 20   # packed values decoded per numpy pass
PAD = bytes(16 * 32 + 8)  # after the payloads: a short block is decoded as a full one, then cut
_RANK = np.arange(BLOCK)
_OFFSET = (np.arange(33)[:, None] * _RANK) >> 3  # byte of value k in a block of width w, from its data start
_SHIFT = ((np.arange(33)[:, None] * _RANK) & 7).astype(np.uint64)
_MASK = ((np.uint64(1) << np.arange(33, dtype=np.uint64)) - np.uint64(1)).astype(np.uint32)


def walk(data, pos, count, end, blocks):
    """Note the blocks of `count` packed values at byte pos of data (bytes) in blocks = (starts, widths,
    counts); returns the position after them."""
    starts, widths, counts = blocks
    while count > 0:
        if pos >= end:
            raise FormatError("a record payload ends before its contents do")
        w = data[pos]
        if w > 32:
            raise FormatError(f"a packed block claims {w} bits per value")
        n = BLOCK if count >= BLOCK else count
        starts.append(pos + 1)
        widths.append(w)
        counts.append(n)
        pos += 1 + ((n * w + 7) >> 3)
        count -= n
    need(pos, end)
    return pos


def decode_blocks(buf, blocks):
    """The noted blocks, each decoded as if it held 128 values: (blocks, 128) uint32. The slots after a short
    block's count are junk; buf (uint8) ends with PAD so that they stay inside it."""
    starts, widths = np.asarray(blocks[0], np.int64), np.asarray(blocks[1], np.intp)
    window = np.ndarray((buf.size - 7,), "<u8", buf, 0, (1,))  # the 8 bytes from every offset, little-endian
    values = (window[starts[:, None] + _OFFSET[widths]] >> _SHIFT[widths]).astype(np.uint32)
    values &= _MASK[widths][:, None]
    return values


def block_values(buf, blocks):
    """The values of the noted blocks, one block after another (uint32)."""
    if not blocks[0]:
        return np.zeros(0, np.uint32)
    return decode_blocks(buf, blocks)[_RANK < np.asarray(blocks[2])[:, None]]


def block_arrays(buf, blocks, count, n):
    """`count` packed arrays of n values each, noted one after another -> (count, n) uint32."""
    if n == 0:
        return np.zeros((count, 0), np.uint32)
    return decode_blocks(buf, blocks).reshape(count, -1)[:, :n]


def unpack(payload, pos, count):
    """`count` bit-packed values at byte pos of a payload -> (uint32 array, position after them)."""
    payload, blocks = bytes(payload), ([], [], [])
    end = walk(payload, pos, count, len(payload), blocks)
    return block_values(np.frombuffer(payload + PAD, np.uint8), blocks), end


def unzigzag(values):
    """Zigzag codes (uint32) -> int32: 0, 1, 2, 3, ... -> 0, -1, 1, -2, ..."""
    return ((values >> 1) ^ (np.uint32(0) - (values & 1))).view(np.int32)


def segment_cumsum(values, counts):
    """Cumulative sums (uint64) that start again at each segment; counts are the segment lengths."""
    total = np.cumsum(values, dtype=np.uint64)
    counts = np.asarray(counts, np.int64)
    start = np.cumsum(counts) - counts
    before = np.zeros(counts.size, np.uint64)
    inner = (start > 0) & (counts > 0)
    before[inner] = total[start[inner] - 1]
    return total - np.repeat(before, counts)
