"""Bare Ward polynomials in the superdimension, including an independent fourth rank."""

import json
from fractions import Fraction as F

import sympy as sp

from annulus import HERE, ward


def main():
    data = json.loads((HERE.parent / "small-matrices/results.json").read_text())
    lines = (HERE / "annulus.log").read_text().splitlines()
    rank = sp.Symbol("N")
    currents = ward.ck.alternating(ward.ins.waves())
    q2 = closed = 0
    for j, (th, root, _, aut) in enumerate(ward.ins.rooted()):
        pos = lines[j].split()
        assert tuple(map(int, pos[:4])) == (*th.pqr, root)
        a, b, e, c, d, f = map(F, pos[4:])
        tree = a + c + (b + d) * rank + (e + f) * rank**2
        fifth = ward.coefficient(5, th, root, aut, currents)
        values = [(row["N"], F(row["theta_roots"][j])) for row in data] + [(5, fifth)]
        bare = sp.interpolate(values, rank).expand()
        assert (bare + tree).subs(rank, 0) == 0
        q2 += bare
        closed += tree
        print(
            *th.pqr,
            root,
            "rank 5",
            fifth,
            "balanced bare",
            bare.subs(rank, 0),
            flush=True,
        )
    fifth = ward.integrate(5, *ward.o2(5))
    outer = [(row["N"], F(row["Q1_O2"])) for row in data] + [(5, fifth)]
    q1 = sp.interpolate(outer, rank).expand()
    d3 = -q1 - q2
    print("Q2 O1 at rank 5", q2.subs(rank, 5))
    print("Q1 O2 at rank 5", fifth)
    for tag, p in [
        ("Q1 O2", q1),
        ("Q2 O1", q2),
        ("Q0 O3", d3),
        ("Q2 closed", closed),
        ("Q2 residual", q2 + closed),
    ]:
        print(tag, sp.factor(p), "balanced", p.subs(rank, 0))
    for row in data:
        assert d3.subs(rank, row["N"]) == F(row["Q0_O3"])
    assert d3.subs(rank, 0) and not (q2 + closed).subs(rank, 0)


if __name__ == "__main__":
    main()
