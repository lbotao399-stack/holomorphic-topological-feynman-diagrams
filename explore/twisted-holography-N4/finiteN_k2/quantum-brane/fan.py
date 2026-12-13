"""Exact absolute-fan tests in the Taylor convention of threshold-quantum/qn.py."""
from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
import json
from math import factorial
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "threshold-quantum"))
import qn
from qn import S

# Isolated process. Add the omitted constant ghost to the polynomial alphabet.
ghost = len(S.KEYS)
assert (0, 0, ()) not in S.KEYIDX
S.KEYS.append((0, 0, ()))
S.KEYIDX[S.KEYS[-1]] = ghost
box = S.Box((3, 3, 3, 3, 3))
box.letters.append(ghost)
for i in range(3):
    box.odd[ghost, i] = box.NODD
    box.NODD += 1
box.MASK = (1 << box.NODD) - 1
top = S.L(0, 0, (1, 2, 3))


def dual(a, matrix):
    return S.tr(S.mm(S.DUAL[a], matrix))


@cache
def tree_letter(x, a):
    # Full Q_0 C=C^2 with the constant ghost explicitly restored.
    out = {}
    if x != ghost:
        for coef, (y, z) in S.ALG.Q[x]:
            for i, j in product(range(3), repeat=2):
                val = dual(a, S.mm(S.BASIS[i], S.BASIS[j]))
                if val:
                    box.add(out, box.monomial([(y, i), (z, j)]), val*coef)
    for i, j in product(range(3), repeat=2):
        pair = S.mm if x == ghost else qn.mcomm
        val = dual(a, pair(S.BASIS[i], S.BASIS[j]))
        if val:
            box.add(out, box.monomial([(ghost, i), (x, j)]), val)
    return out


def absolute(poly, n):
    if n:
        return {k: (-2)**(n-1)*v for k, v in qn.Qn(box, poly, n).items()}
    out = {}
    for x in box.letters:
        for a in range(3):
            part = box.deriv(poly, x, a)
            if part:
                box.add(out, box.mul(tree_letter(x, a), part))
    return out


mask = sum(1 << box.odd[ghost, a] for a in range(3))


def horizontal(poly):
    return {k: v for k, v in poly.items() if not k & mask}


def check(word, depth):
    poly = box.monomial(word)
    assert poly
    steps = [absolute(poly, j) for j in range(depth+1)]
    result = []
    for n in range(depth+1):
        residual, curvature, correction = {}, {}, {}
        terms = 0
        for j in range(n+1):
            part = absolute(steps[j], n-j)
            terms += len(part)
            box.add(residual, part)
            if not any(x == ghost for x, _ in word):
                box.add(curvature, horizontal(absolute(horizontal(steps[j]), n-j)))
        assert not residual, (word, n, len(residual))
        if not any(x == ghost for x, _ in word):
            for a in range(3):
                action = horizontal(box.deriv(steps[0], ghost, a))
                if action and n:
                    c = box.monomial([(ghost, a)])
                    box.add(correction, horizontal(absolute(box.mul(c, action), n)))
            assert correction == {k: -v for k,v in curvature.items()}
        result.append([terms, len(curvature)])
    return result


def extreme(n):
    # Full assignment count on n top spokes and one ghost, using the
    # extremal spinor monomial. At n<=3 also sum every fan component.
    table = qn.spoke_table(n, 0)[((0, 0),)*(n+1)]
    d = {(j, k): v for v, j, k in table}
    total = 0
    factor = factorial(n+1)*S.sigma(())*S.sigma((1,2,3))**n
    for a, b, sign in [(1, 2, 1), (2, 1, -1)]:
        mat = S.BASIS[a]
        for _ in range(n+1):
            mat = qn.mcomm(S.DUAL[0], mat)
        total += sign*factor*d[((n, 0), (0, n)) if a == 1 else ((0, n), (n, 0))]*S.tr(S.mm(mat,S.BASIS[b]))
    total *= (-2)**(n-1)
    assert total == (-2)**n
    if n <= 3:
        full = absolute(box.monomial([(ghost,0)] + [(top,0)]*n), n)
        key, sign = next(iter(box.monomial([(S.L(n,0,()),1),(S.L(0,n,()),2)]).items()))
        assert sign*full[key] == total
    return int(total)


def calculate():
    counts = Counter()
    cases = []
    def record(letters, colors, depth):
        word = list(zip(letters, colors, strict=True))
        data = check(word, depth)
        for j, (terms, curve) in enumerate(data):
            counts[f"squares_{j}"] += 1
            counts[f"terms_{j}"] += terms
            counts[f"curved_inputs_{j}"] += bool(curve)
            counts[f"curvature_terms_{j}"] += curve
        if any(v[1] for v in data):
            cases.append(([S.KEYS[x] for x in letters], colors, data))
    for fields in [(top, top), (top, S.GAMMA[0]), (top, S.C1),
                   (ghost, top), (S.L(1,0,(1,2,3)), S.BETA[0])]:
        for colors in product(range(3), repeat=2):
            record(fields, colors, 2 if fields[0] == fields[1] else 1)
    for fields in [(top,top,S.GAMMA[1]),(ghost,top,top),
                   (ghost,top,top,top), (top,top,top), (top,top,top,S.GAMMA[0])]:
        depth = fields.count(top)
        for colors in [(0,1,2,0), (2,0,2,1), (1,1,1,0)]:
            record(fields, colors[:len(fields)], depth)
    return dict(extreme=[extreme(n) for n in range(1,16)], totals=dict(sorted(counts.items())),
                nonzero=cases)


if __name__ == "__main__":
    answer = json.dumps(calculate(), indent=2) + "\n"
    if sys.argv[1:] == ["--emit"]:
        print(answer, end="")
    else:
        assert answer == (HERE/"fan.json").read_text()
        print("Full absolute squares and all horizontal curvature checks passed")
