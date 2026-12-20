"""Reconstruct the scalar lifts by imposing divergence before eliminating q.

Independent rational check of the nonlinear coefficients used in rank3.py.
"""

import sys
from collections import defaultdict
from fractions import Fraction
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import rank3


# At most one z derivative on a term of the scalar variation.
# Keep one extra z power on both sides of a vector bracket.
def product(f, g):
    result = defaultdict(int)
    for (p, s, word), x in f.items():
        for (i, j, other), y in g.items():
            if p + i <= 4 and s + j <= 12:
                result[p + i, s + j, tuple(sorted(word + other))] += x * y
    return {k: v for k, v in result.items() if v}


def add(*terms):
    out = defaultdict(int)
    for f, c in terms:
        for k, v in f.items():
            out[k] += c * v
    return {k: v for k, v in out.items() if v}


def dz(f):
    return {(p - 1, s, h): p * c for (p, s, h), c in f.items() if p}


def dy(f):
    return {(p, s - 1, h): s * c for (p, s, h), c in f.items() if s}


def integrate(f):
    return {(p, s + 1, h): Fraction(c, s + 1) for (p, s, h), c in f.items() if s < 12}


H = {
    (p, s, (("Y", p, s),)): 1
    for p in range(5)
    for s in range(1, 13)
    if p + s >= 3 or (p, s) == (1, 1)
}


def lift(field):
    kind, v, w = field
    # A, B are the prescribed action on z, R. Constants in B never
    # contribute to the positive y powers tested here.
    mon = {(v, 0, ()): 1}
    a = defaultdict(dict)
    b = defaultdict(dict)
    u = {}
    B = defaultdict(dict)
    if kind == "A":
        a[0] = mon
        for _ in range(w):
            for i in range(w, -1, -1):
                a[i] = add((product(H, a[i]), 1), (a.get(i - 1, {}), 1))
        # B at fixed R, then substitute R=q+H
        for i in range(w + 2):
            B[i] = add((dz(mon), -Fraction(1, w + 1)) if i == w + 1 else ({}, 0))
        power = {0: {(0, 0, ()): 1}}
        for _ in range(w + 1):
            power = {
                i: add((product(H, power.get(i, {})), 1), (power.get(i - 1, {}), 1))
                for i in range(w + 2)
            }
        for i in range(w + 2):
            B[i] = product(B[w + 1], power[i])
    # Impose V(R)-B independent of q, with V^q=2q u. Then solve divergence.
    for i in range(w, -1, -1):
        u[i] = add(
            (B[i + 1], Fraction(1, 2)),
            (product(a[i + 1], dz(H)), -Fraction(1, 2)),
            (product(b[i + 1], dy(H)), -Fraction(1, 2)),
        )
        rhs = add((dz(a[i]), -1), (u[i], -2 * i - 3))
        b[i] = add((integrate(rhs), 1), (mon, int(kind == "D" and i == w)))
        assert all(
            s == 12 for _, s, _ in add((dz(a[i]), 1), (dy(b[i]), 1), (u[i], 2 * i + 3))
        )
    variation = add((product(a[0], dz(H)), 1), (product(b[0], dy(H)), 1), (B[0], -1))
    return variation, tuple(
        {i: {k: c for k, c in poly.items() if k[1] <= 1} for i, poly in slot.items()}
        for slot in (a, b, u)
    )


def main():
    rows = [r for d in (16, 17, 18) for r in rank3.rows(d) if not (r[0] + r[1])]
    outputs = {l for r in rows for l in r[-1]}
    assert max(p + s for k, p, s in outputs if k == "Y") <= 11
    assert max(p for k, p, s in outputs) <= 3
    assert max(p + 2 * s for k, p, s in outputs if k != "Y") <= 7
    inputs = [rank3.C] + [
        (kind, v, w)
        for kind in ("A", "D")
        for v in range(5)
        for w in range(6)
        if 2 <= v + 2 * w <= 10
    ]
    fields = {}
    found = defaultdict(dict)
    for letter in inputs:
        delta, fields[letter] = lift(letter)
        for (p, s, h), c in delta.items():
            if s and len(h) > 1:
                found["Y", p, s][(letter,) + h] = -c

    # At y=0 each vector is independent of the odd parameters. Only
    # the spatial part of the commutator is needed on this section.
    def act(left, right):
        a, b, u = fields[left]
        for species, target in zip(("A", "D"), fields[right][:2]):
            for i, F in target.items():
                for j in u:
                    for (p, s, h), c in add(
                        (product(a[j], dz(F)), 1),
                        (product(b[j], dy(F)), 1),
                        (product(u[j], F), 2 * i),
                    ).items():
                        if s == 0 and h:
                            yield (species, p, i + j), h, c

    for left in inputs:
        for right in inputs:
            if left == right:
                continue
            for dst, h, c in act(left, right):
                if dst not in outputs:
                    continue
                # rank3 uses D_{v,0} first for each nonlinear term.
                order = lambda v: (v[0] != "D" or v[2] != 0, v)
                if order(left) < order(right):
                    key = left, right, *h
                else:
                    key = right, left, *h
                    c = -c
                found[dst][key] = found[dst].get(key, 0) - c
    counts = defaultdict(int)
    for dst in outputs:
        d = {
            seq: rank3.ratio(c.numerator, c.denominator)
            for seq, c in found[dst].items()
            if c
        }
        assert d == rank3.corrections(dst), (dst, d, rank3.corrections(dst))
        counts[dst[0]] += len(d)
    print("scalar generators", len(outputs), "spatial lifts", len(fields))
    print(
        "matched nonlinear coefficients",
        sorted(counts.items()),
        "total",
        sum(counts.values()),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions.")
    main()
