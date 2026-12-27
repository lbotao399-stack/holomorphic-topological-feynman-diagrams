"""Once-marked four-loop soft integral. Finish the four paired-edge classes."""

import sys
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from struct import iter_unpack

import networkx as nx
from flint import fmpq, fmpz_mpoly_ctx

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import soft_double as sd
import soft_pairs as sp
from marked_pairs import direct, fixed, report, run, scalar
from soft_core import graphs, gutil
from soft_sites import census, reduced

# Match four-input graph numbers to the three-input census.
on_edge = {16: 32, 18: 35, 30: 42}


def support(i):
    """Check convergence before the fractions are integrated. Keep the soft fraction symbolic."""
    e, f, *_ = sd.edges(i)
    edges = tuple((c[0], c[-1]) for c in sd.template(i))
    cotrees = {tuple(int(j in c) for j in range(9)) for c in gutil.cotrees(edges)}
    T = fmpz_mpoly_ctx.get([f"T{j}" for j in range(9)] + ["b", "a"]).gens()
    pred = sd.core(i, T[:9], T[9])
    count = 0
    for g in range(9):
        if g == f:
            continue
        if g == e:
            if i not in on_edge:
                continue
            U, _, _, bare, Z, V = sp.align(on_edge[i], T[:9], T[9])
            V = (*V, U)
        else:
            bare, Z, V = pred(g, 2 * T[10])
            if i == 29 and g == 2:
                assert not any(bare)
                continue
            assert not bare[1] and not bare[4]
        for p in (*V, *(h for row in Z for h in row)):
            assert all(tuple(map(int, raw[:9])) in cotrees for raw, w in p.terms())
        powers = {
            tuple(
                int(raw[j]) + 1 + (j == e) + 2 * (j == f) + (j == g) for j in range(9)
            )
            for p in bare
            for raw, w in p.terms()
        }
        assert powers and all(gutil.convergent(edges, v, F(11, 2)) for v in powers)
        count += len(powers)
    print("bare supports", i, count, "area cotrees", len(cotrees), flush=True)


def check_sum(i, divisor):
    """Check the signed sum of every soft placement before integrating hard fractions."""
    e, f, *_ = sd.edges(i)
    b, c, d = F(2, 7), F(7, 9), F(2, 9)
    T = list(map(F, [2, 3, 5, 7, 11, 13, 17, 19, 23]))
    T[e], T[f] = F(7), F(9)
    E = []
    t = []
    for j, row in enumerate(sd.template(i)):
        chain = [v - int(v > 6) for v in row if v != 6]
        E.extend(pairwise(chain))
        fractions = [1] + {e: [b], f: [c, d]}.get(j, []) + [0]
        t.extend(T[j] * (x - y) for x, y in pairwise(fractions))
    assert len(t) == 12 and all(h.denominator == 1 for h in t)
    value = reduced(E, list(map(int, t)))[1]
    signed = 0
    if i in on_edge:
        k = on_edge[i]
        assert graphs[k]["aut"] == 2 * divisor
        for u, a, weight in [(0, (1 + b) / 2, 1 - b), (1, b / 2, b)]:
            signed += 2 * T[e] * weight * fixed(k, None, T, a, b, c, d, u)
    slots = set(range(9)) - {e, f} - ({2} if i == 29 else set())
    for g in sorted(slots):
        direct(i, g)
        signed -= T[g] * fixed(i, g, T, F(1, 2), b, c, d)
    assert sd.shuffle[i] * signed == value and value
    print("summed placements", i, "marked alternating controls", len(slots), flush=True)


def readback(path, T):
    """Evaluate the emitted signed records in bounded memory."""

    def powers(x, y, z):
        return [
            [[x**i * y**j * z**k for k in range(17)] for j in range(17)]
            for i in range(17)
        ]

    A = powers(*T[:3])
    B = powers(*T[3:6])
    C = [[T[6] ** i * T[7] ** j for j in range(17)] for i in range(17)]
    total = 0
    with path.open("rb") as f:
        while data := f.read(24 * 65536):
            for i, j, k, l, m, n, p, q, lo, hi in iter_unpack("<8BQq", data):
                total += ((hi << 64) + lo) * A[i][j][k] * B[l][m][n] * C[p][q]
    return total


def paired():
    """Read the already divided paired graph answers and verify their subtotal."""
    lines = (here / "marked_pairs.log").read_text().splitlines()
    rows = {
        int(v[1]): tuple(map(fmpq, v[6:8]))
        for line in lines
        if (v := line.split())[0] == "row"
    }
    assert set(rows) == set(on_edge.values())
    assert tuple(map(sum, zip(*rows.values()))) == tuple(
        map(fmpq, lines[-1].split()[2:4])
    )
    return rows


def finish(values):
    base = paired()
    off = tuple(map(sum, zip(*values.values())))
    report("off-edge subtotal", off)
    total = []
    for i, part in values.items():
        row = base[on_edge[i]] if i in on_edge else (0, 0)
        full = tuple(x + y for x, y in zip(part, row))
        report(f"class {i}", full)
        total.append(full)
    result = tuple(map(sum, zip(*total)))
    assert result == tuple(x + sum(z) for x, z in zip(off, zip(*base.values())))
    report("four classes", result)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    old = census()
    original = [
        nx.MultiGraph([edge for p in row["chains"] for edge in pairwise(p)])
        for row in graphs
    ]
    divisors = {}
    for i in sd.gs:
        ids = {(j, v) for j, v in old[i][2] if j in on_edge.values()}
        assert ids == (
            {(on_edge[i], v) for v in range(6, 10)} if i in on_edge else set()
        )
        divisors[i] = sd.check_slots(i, original, old)
        check_sum(i, divisors[i])
        support(i)
        scalar(i, False)
    assert sum(len(old[i][2]) for i in sd.gs) == 34
    rows = {i: run(i, False, divisors[i], readback) for i in sd.gs}
    finish(rows)
