"""Exact six-loop word replay with canonical sources; no saved kernel lookup."""

from fractions import Fraction as F
from math import prod
from pathlib import Path
import sys

import build_db as B

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [
    str(ROOT / "code"),
    str(ROOT / "explore/circuit-general/six-loop-source-polynomials"),
]


def dipole(db, first, threads=2):
    from source_polynomial import evaluate, graph_for, FAMILY

    entry = db["values"][first]
    p = db["provenance"][entry["provenance"][0]]
    shape = p["locator"].split("[")[1].split("]")[0]
    g = graph_for(FAMILY[shape][0])
    assert [list(e) for e in g.edges] == p["graph"]["edges"]
    gid, lab, _, _, eps = B.locate(2, g.nv, g.edges)[0]
    assert entry["id"] == gid
    rows = [[F(x) for x in row] for row in p["sources"]]
    canonical, [(_, sign, ambiguous)] = B.canon_fixed(gid, B.move_rows(rows, lab), [()])
    assert not ambiguous
    got = evaluate(shape, rows, threads=threads)
    assert int(got["modulus"]) > 2 * max(map(int, got["absolute_integer_bounds"]))
    bare = B.scale(B.norm(got["channels"]), eps * sign)
    assert bare
    print(
        shape,
        len(got["primes"]),
        "primes",
        int(got["modulus"]).bit_length(),
        "bits",
        "bare",
        B.qstr(bare),
        flush=True,
    )
    for v, power in zip(
        db["values"][first : first + 6], (0, 1, 2, 3, 12, 100), strict=True
    ):
        assert v["id"] == gid and v["sources"] == [
            [str(x) for x in a] for a in canonical
        ]
        factor = F(1)
        if power:
            [(e, i, order)] = v["word"]
            assert order == power
            a, b = B.BYID[gid]["edges"][e]
            strength = canonical[a][i]
            assert strength and all(
                row[i] == strength * (int(j == a) - int(j == b))
                for j, row in enumerate(canonical)
            )
            factor = strength**power * prod(F(2 + j, 8 + j) for j in range(power))
        else:
            assert not v["word"]
        assert B.qstr(B.scale(bare, factor)) == v["value"]
        print(v["uid"], "order", power, "factor", str(factor), "PASS", flush=True)


def zero(db):
    # For the symmetric bivalent assignment use a three-cycle. On
    # column currents it acts by a matrix with characteristic t^2+t+1.
    entry = db["values"][32831]
    [(e, i, power)] = entry["word"]
    assert power == 1
    rows = [[F(x) for x in row] for row in entry["sources"]]
    changed = [[-y, x - y] for x, y in rows]
    assert [1, 0] in rows and [0, 1] in rows
    assert any(
        B.move_rows(rows, p) == changed and order[e] == e and (-1) ** rev[e] * eps == 1
        for p, order, rev, eps in B.aut(entry["id"])
    )
    assert not entry["value"]
    print(entry["uid"], "three-cycle fixed edge", e, "component", i, "PASS")


if __name__ == "__main__":
    import validate_db as V

    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    data = V.load()
    zero(data)
    for start in (32909, 32903, 32915):
        dipole(data, start)
