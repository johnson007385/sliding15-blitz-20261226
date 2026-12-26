#!/usr/bin/env python3
"""Exact fastest solver for the 4x4 sliding 15-puzzle.

Method
------
Additive (disjoint) pattern databases, two tile partitions at once:

  partition A (4-4-4-3): {1,2,5,6} {3,4,7,8} {9,10,13,14} {11,12,15}
  partition B (5-5-5):   {1,2,3,4,5} {6,7,8,9,10} {11,12,13,14,15}

For one group of tiles the table in ``table.txt`` stores, for every
placement of those tiles together with the blank, the fewest moves of
*group* tiles that bring the group home (moves of other tiles, which
only move the blank around, cost 0 in that group's table).  Summed over
the disjoint groups of a partition this is a lower bound on the number
of moves still needed: every real move slides exactly one tile, so it
is charged to exactly one group of the partition.  The heuristic is the
maximum of the two partition sums, hence also a lower bound, and it is
consistent (one move changes each partition sum by at most one).

Only the excess of a table entry over the group's Manhattan sum is
stored.  That excess is always even, so half of it fits in a nibble;
the nibble-packed tables are lzma-compressed and base64-encoded in
``table.txt`` (one table per blank-line-separated block, in the group
order above).  At run time the Manhattan sum of the whole board is
tracked incrementally and each partition sum is
``manhattan + sum of group excesses``.

Search is exact A* with a bucket priority queue keyed by f = g + h
(inside one f bucket the largest g, i.e. smallest h, is opened first).
The answer printed for a board is the g of the solved board when it is
opened, which A* with an admissible heuristic proves optimal: every
board that could lead to a shorter solution has f below that g and is
opened first.

Input is the single ``.in`` file in the input directory: boards back
to back, four lines of four integers each, read to end of file.  The
output file holds one line per board, the fewest moves, in order.
"""

import base64
import lzma
import os
import sys

GROUPS = (
    (1, 2, 5, 6),
    (3, 4, 7, 8),
    (9, 10, 13, 14),
    (11, 12, 15),
    (1, 2, 3, 4, 5),
    (6, 7, 8, 9, 10),
    (11, 12, 13, 14, 15),
)
# Groups 0..3 form partition A, groups 4..6 form partition B.
SPLIT = 4

# Neighbours of each cell, as (cell, nibble shift of that cell in the
# 64-bit board integer).  Board integer: cell p holds its tile in the
# nibble at shift 4 * (15 - p).
ADJ = []
for _p in range(16):
    _r, _c = _p // 4, _p % 4
    _a = []
    if _r > 0:
        _a.append((_p - 4, 4 * (15 - (_p - 4))))
    if _r < 3:
        _a.append((_p + 4, 4 * (15 - (_p + 4))))
    if _c > 0:
        _a.append((_p - 1, 4 * (15 - (_p - 1))))
    if _c < 3:
        _a.append((_p + 1, 4 * (15 - (_p + 1))))
    ADJ.append(tuple(_a))
ADJ = tuple(ADJ)

GOAL = 0
for _i in range(15):
    GOAL |= (_i + 1) << (4 * (15 - _i))

# MDIST[tile][cell] = Manhattan distance from cell to the tile's home.
MDIST = [None] + [
    tuple(abs(p // 4 - (t - 1) // 4) + abs(p % 4 - (t - 1) % 4)
          for p in range(16))
    for t in range(1, 16)
]


def load_tables():
    """Decompress the seven pattern tables from table.txt."""
    here = os.path.dirname(os.path.abspath(__file__))
    with open(os.path.join(here, "table.txt"), "r", encoding="utf-8") as fh:
        blocks = fh.read().split("\n\n")
    tables = []
    for block in blocks:
        block = "".join(block.split())
        if block:
            tables.append(lzma.decompress(base64.b64decode(block)))
    assert len(tables) == len(GROUPS)
    return tables


TABLES = load_tables()

# Per tile, everything the search needs to update the two groups (one
# per partition) that contain it:
#   (tableA, digit shift in group code A, pack shift A, code mask A,
#    value shift A, tableB, digit shift B, pack shift B, code mask B,
#    value shift B)
# A group code packs the cell of each group tile in 4 bits, first tile
# most significant.  The two partitions' codes are packed separately
# into two integers.  Stored group values are the halved excesses,
# packed 3 bits each into one integer (value shift = 3 * group index).
TINFO = {}
for _part, _groups in enumerate((GROUPS[:SPLIT], GROUPS[SPLIT:])):
    _psh = 0
    for _gi, _g in enumerate(_groups):
        _fi = _gi if _part == 0 else SPLIT + _gi
        _width = 4 * len(_g)
        for _ii, _t in enumerate(_g):
            _entry = TINFO.setdefault(_t, [None, None])
            _entry[_part] = (
                TABLES[_fi],
                4 * (len(_g) - 1 - _ii),
                _psh,
                (1 << _width) - 1,
                3 * _fi,
            )
        _psh += _width
for _t in TINFO:
    TINFO[_t] = TINFO[_t][0] + TINFO[_t][1]


def group_excess2(table, code, blank):
    """Halved excess over Manhattan for a group placement + blank."""
    idx = (code << 4) | blank
    byte = table[idx >> 1]
    return (byte >> (4 - ((idx & 1) << 2))) & 15


def solve(board):
    """Fewest moves to solve one board (tuple/list of 16 ints)."""
    pos = [0] * 16
    for i, t in enumerate(board):
        pos[t] = i
    blank = pos[0]
    manh = 0
    for t in range(1, 16):
        manh += MDIST[t][pos[t]]
    cps = [0, 0]          # packed group codes, one integer per partition
    excess = [0, 0]       # summed group excesses per partition
    vals = 0              # halved excess of each group, 3 bits each
    fi = 0
    for part, groups in enumerate((GROUPS[:SPLIT], GROUPS[SPLIT:])):
        psh = 0
        for g in groups:
            code = 0
            for t in g:
                code = (code << 4) | pos[t]
            cps[part] |= code << psh
            psh += 4 * len(g)
            v = group_excess2(TABLES[fi], code, blank)
            excess[part] += 2 * v
            vals |= v << (3 * fi)
            fi += 1
    h = manh + (excess[0] if excess[0] > excess[1] else excess[1])
    if h == 0:
        return 0
    bint = 0
    for i, t in enumerate(board):
        bint |= t << (4 * (15 - i))

    # Bucket queue: buckets[f][g] is a stack of entries.  An entry is
    # (board int, packed codes A, packed codes B, misc) with misc
    # packing blank (4 bits), previous blank cell (5 bits, 16 = none),
    # Manhattan sum (7 bits), excess sums A and B (6 bits each) and
    # the per-group halved excesses (3 bits each).
    buckets = [[[] for _ in range(96)] for _ in range(96)]
    gmax = [-1] * 96
    misc = (blank | (16 << 4) | (manh << 9) | (excess[0] << 16)
            | (excess[1] << 22) | (vals << 28))
    buckets[h][0].append((bint, cps[0], cps[1], misc))
    gmax[h] = 0
    seen = {bint: 0}
    adj = ADJ
    tinfo = TINFO
    mdist = MDIST
    goal = GOAL
    f = h
    while f < 96:
        bf = buckets[f]
        while gmax[f] >= 0:
            g = gmax[f]
            bg = bf[g]
            if not bg:
                gmax[f] = g - 1
                continue
            b, cp0, cp1, misc = bg.pop()
            if g > seen.get(b, 999):
                continue
            if b == goal:
                return g
            ng = g + 1
            blank = misc & 15
            prev = (misc >> 4) & 31
            manh = (misc >> 9) & 127
            e0 = (misc >> 16) & 63
            e1 = (misc >> 22) & 63
            vals = misc >> 28
            bs = 4 * (15 - blank)
            for nb, ns in adj[blank]:
                if nb == prev:
                    continue
                tile = (b >> ns) & 15
                nbint = b - (tile << ns) + (tile << bs)
                if seen.get(nbint, 999) <= ng:
                    continue
                seen[nbint] = ng
                (tab0, sh0, psh0, mask0, vsh0,
                 tab1, sh1, psh1, mask1, vsh1) = tinfo[tile]
                # Partition A group containing this tile.
                old0 = (cp0 >> psh0) & mask0
                new0 = old0 + ((blank - nb) << sh0)
                idx0 = (new0 << 4) | nb
                nv0 = (tab0[idx0 >> 1] >> (4 - ((idx0 & 1) << 2))) & 15
                ov0 = (vals >> vsh0) & 7
                ne0 = e0 + 2 * (nv0 - ov0)
                # Partition B group containing this tile.
                old1 = (cp1 >> psh1) & mask1
                new1 = old1 + ((blank - nb) << sh1)
                idx1 = (new1 << 4) | nb
                nv1 = (tab1[idx1 >> 1] >> (4 - ((idx1 & 1) << 2))) & 15
                ov1 = (vals >> vsh1) & 7
                ne1 = e1 + 2 * (nv1 - ov1)
                nmanh = manh + mdist[tile][blank] - mdist[tile][nb]
                nh = nmanh + (ne0 if ne0 > ne1 else ne1)
                nf = ng + nh
                nvals = vals + ((nv0 - ov0) << vsh0) + ((nv1 - ov1) << vsh1)
                nmisc = (nb | (blank << 4) | (nmanh << 9) | (ne0 << 16)
                         | (ne1 << 22) | (nvals << 28))
                buckets[nf][ng].append(
                    (nbint,
                     cp0 + ((new0 - old0) << psh0),
                     cp1 + ((new1 - old1) << psh1),
                     nmisc))
                if ng > gmax[nf]:
                    gmax[nf] = ng
        f += 1
    raise RuntimeError("no solution found (board must be solvable)")


def solve_text(text):
    nums = [int(x) for x in text.split()]
    answers = []
    for i in range(0, len(nums) - 15, 16):
        answers.append(str(solve(nums[i:i + 16])))
    return "\n".join(answers) + ("\n" if answers else "")


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    names = []
    if os.path.isdir(in_dir):
        names = sorted(n for n in os.listdir(in_dir) if n.endswith(".in"))
    if names:
        name = names[0]
        with open(os.path.join(in_dir, name), "r", encoding="utf-8") as fh:
            text = fh.read()
        os.makedirs(out_dir, exist_ok=True)
        out_name = name[:-3] + ".out"
        with open(os.path.join(out_dir, out_name), "w",
                  encoding="utf-8") as fh:
            fh.write(solve_text(text))
    else:
        # No mounted input file: fall back to stdin/stdout so the
        # program can be tried by hand on a sample board.
        sys.stdout.write(solve_text(sys.stdin.read()))


if __name__ == "__main__":
    main()
