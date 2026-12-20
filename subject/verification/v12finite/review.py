"""Check the complete finite BF rank transcript independently of the C++ basis."""

from collections import Counter
from pathlib import Path

LIMITS = {2: 14, 3: 8}


def multiply(bounds, dx, dy, bcount, ghosts, root):
    """Multiply by one symmetric or exterior factor, graded by total weight."""
    dh, dk = root
    w = dx + dy
    blocks = range(len(bounds) - w)
    for weight in reversed(blocks) if ghosts % 2 else blocks:
        for (x, y, m, g, h, k), mult in bounds[weight].items():
            bounds[weight + w][
                x + dx, y + dy, m + bcount, g + ghosts, h + dh, k + dk
            ] += mult


def dimensions(n):
    bound = LIMITS[n]
    weights = [(1, 0), (-1, 0), (0, 0)]
    numerator = {(0, 0): 1, (1, 0): -1}
    if n == 3:
        weights += [(0, 1), (0, -1), (1, 1), (-1, -1), (0, 0)]
        numerator.update({(0, 1): -1, (2, 1): 1, (1, 2): 1, (2, 2): -1})
    blocks = [Counter() for _ in range(bound + 1)]
    blocks[0][0, 0, 0, 0, 0, 0] = 1
    for degree in range(1, bound + 1):
        for dx in range(degree + 1):
            dy = degree - dx
            for root in weights:
                multiply(blocks, dx, dy, 0, 1, root)
                if dx and dy:
                    multiply(blocks, dx, dy, 1, 0, root)
    dims = Counter()
    raw = 0
    for block in blocks:
        for (x, y, m, g, h, k), coeff in block.items():
            dims[x, y, m, g] += coeff * numerator.get((h, k), 0)
            raw += coeff
    assert min(dims.values()) >= 0
    return raw, +dims


def table2():
    # Half-plane transcription of the incremental columns of Table 2.
    # Restore m powers of pq from x^m, and strip the (-1)^g sign.
    base = Counter({(0, 0, 0, 0): 1})
    for w in range(2, 7):
        for x in range(1, w // 2 + 1):
            y = w - x
            base[x, y, 0, 2] += 1
            base[x, y, 1, 1] += int(x >= 2) + int(y >= 2)
            base[x, y, 2, 0] += int(x >= 2)
    for key in [(2, 4, 0, 4), (3, 3, 0, 4), (2, 4, 1, 3), (3, 3, 1, 3), (3, 3, 2, 2)]:
        base[key] += 1
    n3 = +base
    for w in range(4, 7):
        for x in range(2, w // 2 + 1):
            y = w - x
            n3[x, y, 0, 4] += 1
            n3[x, y, 1, 2] += 1
            if w >= 5:
                n3[x, y, 1, 3] += 3 if x == y else 1
                n3[x, y, 2, 1] += 2 if x == y else 1
    n3[3, 3, 2, 2] += 1
    n3[3, 3, 3, 0] += 1
    stable = +n3
    for g in (2, 4, 6):
        stable[3, 3, 3 - g // 2, g] += 1
    # Free stable tree algebra on all jets of A_n, B_n, C_n.
    blocks = [Counter() for _ in range(7)]
    blocks[0][0, 0, 0, 0, 0, 0] = 1
    for g, dx, dy in [(0, 0, 0), (1, 0, 1), (1, 1, 0), (2, 1, 1)]:
        for m in range(2 - g, 4):
            for x in range(m + dx, 7):
                for y in range(m + dy, 7 - x):
                    multiply(blocks, x, y, m, g, (0, 0))
    assert stable == {
        (x, y, m, g): v
        for block in blocks
        for (x, y, m, g, _, _), v in block.items()
        if x <= y
    }
    return {2: +base, 3: +n3}


def audit(n, rows, printed):
    data = {}
    for rank, x, y, m, g, d, r0, h0, r1, h1, witness in rows:
        if rank != n:
            continue
        assert x <= y and d > 0 and min(r0, h0, r1, h1) >= 0
        for i, j in {(x, y), (y, x)}:
            assert (i, j, m, g) not in data
            data[i, j, m, g] = (d, r0, h0, r1, h1, witness)
    raw, dims = dimensions(n)
    assert dict(dims) == {k: v[0] for k, v in data.items()}
    assert {
        k: v[2] for k, v in data.items() if k[0] <= k[1] and sum(k[:2]) <= 6 and v[2]
    } == printed
    survivors = {}
    tests = {}
    totals = Counter()
    for (x, y, m, g), (d, r0, h0, r1, h1, wit) in data.items():
        assert h0 == d - r0 - data.get((x, y, m, g - 1), (0,) * 6)[1]
        assert h1 == h0 - r1 - data.get((x, y, m + 1, g - 1), (0,) * 6)[3]
        if h1:
            assert x == y and h1 == 1
            survivors[x, m, g] = (-1) ** g
        if wit:
            assert x == y
            tests[x, m, g] = wit
        totals[x + y] += h0
    expected = [(0, 0, 0), (1, 0, 2)]
    expected += (
        [(3, 2, 2), (5, 4, 2), (5, 1, 5), (6, 2, 4), (7, 6, 2), (7, 3, 5)]
        if n == 2
        else [(2, 1, 2), (2, 0, 4), (4, 3, 2), (4, 2, 4)]
    )
    assert survivors == {k: (-1) ** k[-1] for k in expected}
    assert tests == {
        k: -1 if k == (6, 2, 4) else 1
        for k in expected
        if 0 < k[0] and (n == 2 or k[0] < 4)
    }
    arrows = [
        (x, m, g, r)
        for x, m, g in survivors
        for r in range(2, m + 1)
        if (x, m - r, g + 1) in survivors
    ]
    assert not arrows
    print(
        f"SU({n}) M_R <= {LIMITS[n]}: {raw} colour monomials, {sum(dims.values())} singlets, max block {max(dims.values())}"
    )
    print(
        "total dim, rank Q0, dim H(Q0), rank d1, dim H(d1):",
        *(sum(col) for col in list(zip(*data.values()))[:5]),
    )
    print("tree dimensions by M_R from 0:", *(totals[w] for w in range(LIMITS[n] + 1)))
    print(
        "one-loop support (n1=n2, b count, ghost degree, sign):",
        sorted((*k, v) for k, v in survivors.items()),
    )
    print("off-diagonal survivors 0, higher-page arrows 0")


def main():
    assert __debug__
    rows = [
        tuple(map(int, line.split()))
        for line in Path(__file__).with_name("ranks.txt").read_text().splitlines()
    ]
    assert all(r[0] in LIMITS for r in rows)
    printed = table2()
    for n in LIMITS:
        audit(n, rows, printed[n])
    print(
        f"verified {len(rows)} nonempty half-plane records and Table 2 through M_R = 6"
    )
    stable = [Counter() for _ in range(15)]
    stable[0][0, 0, 0, 0, 0, 0] = 1
    for s in range(1, 8):
        multiply(stable, s, s, s - 1, 2, (0, 0))
    parts = [sum(block.values()) for block in stable[::2]]
    assert parts == [1, 1, 2, 3, 5, 7, 11, 15]
    print("stable one-loop dimensions at even M_R from 0 to 14:", *parts)


if __name__ == "__main__":
    main()
