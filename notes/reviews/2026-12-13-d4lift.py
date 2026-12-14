"""Exact rational neutral, relative J=6 computation. Run with ordinary Python."""

from collections import defaultdict
from functools import lru_cache
from fractions import Fraction as F
from itertools import permutations, product
from math import comb
import json

# Raw jets in order B, phi_1,phi_2,psi_1,psi_2,ghost. Type >= 3 is odd.
GHOST = 5
TARGET = ((5, 1), (5, 2), (5, 3))


def sign(n):
    return (-1) ** n


def wick_check():
    # Only odd legs are recorded. Vertex i contributes 2i=psi,2i+1=c.
    # Odd input moved to the front of the external word, when needed.
    def parity(order):
        assert sorted(order) == list(range(len(order)))
        return sign(sum(a > b for j, a in enumerate(order) for b in order[j + 1 :]))

    for n in (2, 4):
        middle = [x for i in range(1, n) for x in (2 * i + 2, 2 * i + 1)]
        assert parity([2, 0] + middle + [2 * n + 1, 1]) == 1
        for u, v in product((0, 1), repeat=2):
            assert parity(
                [2, 1 - u] + middle + [2 * n + 1 + v, u] + [2 * n + 1] * v
            ) == sign(1 + u + v)


def basis(absolute=False):
    out = defaultdict(list)
    for a in range(7):
        for u in range(a + 1):
            for v in range(a - u + 1):
                for c in range(7):
                    kinds = (
                        [0] * (a - u - v)
                        + [1] * u
                        + [2] * v
                        + [3] * u
                        + [4] * v
                        + [5] * c
                    )

                    def emit(prefix, rem):
                        if len(prefix) == len(kinds):
                            if not rem:
                                out[u + v + c, a].append(prefix)
                            return
                        kind = kinds[len(prefix)]
                        if prefix and kind == prefix[-1][0]:
                            low = prefix[-1][1] + (kind >= 3)
                        else:
                            low = int(kind == GHOST and not absolute)
                        for d in range(low, rem + 1):
                            emit(prefix + ((kind, d),), rem - d)

                    emit((), 6 - a)
    assert len(set(sum(out.values(), []))) == sum(map(len, out.values()))
    return out


def add(d, key, c):
    if c:
        n = d.get(key, 0) + c
        if n:
            d[key] = n
        elif key in d:
            del d[key]


def plus(a, b, mul=1):
    for key, c in b.items():
        add(a, key, c * mul)
    return a


def word(out, letters, coeff):
    odds = [x for x in letters if x[0] >= 3]
    if len(set(odds)) < len(odds):
        return
    inversions = sum(x > y for i, x in enumerate(odds) for y in odds[i + 1 :])
    add(out, tuple(sorted(letters)), sign(inversions) * coeff)


def classical(m, q):
    out = {}
    for i, (k, d) in enumerate(m):
        scale = sign(sum(x >= 3 for x, j in m[:i]))

        def term(a, b, c):
            word(out, m[:i] + (a, b) + m[i + 1 :], scale * c)

        if k == 0:
            for f in (1, 2):
                for l in range(d + 1):
                    term((f + 2, l), (f, d - l), -q[f - 1] * comb(d, l))
        elif k != GHOST:
            for l in range(d + 1):
                term((GHOST, l), (k, d - l), sign(k >= 3) * q[(k - 1) % 2] * comb(d, l))
    return out


@lru_cache(None)
def poch(x, n):
    return F(1) if not n else x * poch(x + 1, n - 1)


@lru_cache(None)
def fan(j, k, l):
    # x=hp+rW, y=tW, z=h'q+sW, W=(1-h)p+(1-h')q.
    # Output exponent of p, exponent of q, coefficient (including bare pq/3).
    d = defaultdict(F)
    for i, m in product(range(j + 1), range(l + 1)):
        n = i + k + m
        c = (
            F(comb(j, i) * comb(l, m), 3)
            * poch(F(1, 2), i)
            * poch(F(1, 2), m)
            * poch(F(3, 2), k)
            / poch(F(5, 2), n)
        )
        for u in range(n + 1):
            val = (
                c
                * comb(n, u)
                / (
                    (u + 1)
                    * comb(j - i + u + 1, u + 1)
                    * (n - u + 1)
                    * comb(l - m + n - u + 1, n - u + 1)
                )
            )
            d[1 + j - i + u, 1 + l - m + n - u] += val
    return [(a, b, x) for (a, b), x in d.items() if x]


@lru_cache(None)
def tad(j, k):
    # Left endpoint at 0 and right endpoint at the root, sources (1,-1).
    # Currents *into* the latter are h'-sW, (1-h')+sW, W=h'-h.
    answer = F(0)
    for i, m in product(range(j + 1), range(k + 1)):
        n = i + m
        c = sign(i) * comb(j, i) * comb(k, m) * poch(F(1, 2), n) / poch(F(5, 2), n)
        for u in range(n + 1):
            alpha = j - i + n - u
            beta = k - m
            answer += (
                c
                * sign(u)
                * comb(n, u)
                / ((u + 1) * (alpha + beta + 1) * comb(alpha + beta, alpha))
            )
    return answer / 3


def two(m, q):
    out = {}
    idx = [[i for i, (k, d) in enumerate(m) if k == x] for x in range(6)]
    for i, j in permutations(idx[0], 2):
        v, w = m[i][1], m[j][1]
        rest = tuple(x for b, x in enumerate(m) if b not in (i, j))
        word(out, ((GHOST, 2 + v + w),) + rest, sum(x**3 for x in q) * tad(v, w))
    for f in (1, 2):
        for i, j, l in product(idx[0] + idx[f], idx[0], idx[0] + idx[f + 2]):
            if len({i, j, l}) != 3:
                continue
            left = m[i][0] != 0
            right = m[l][0] != 0
            rest = tuple(x for b, x in enumerate(m) if b not in (i, j, l))
            eps = sign(1 + left + right + right * sum(k >= 3 for k, d in m[:l]))
            for a, b, c in fan(m[i][1], m[j][1], m[l][1]):
                output = ((GHOST if left else f + 2, a), (GHOST if right else f, b))
                word(out, output + rest, eps * q[f - 1] ** 3 * c)
    return out


def four(m, q):
    # Restricted to R=2,a=4 and its product with c_0.
    ghost = [d for k, d in m if k == 5 and d]
    if ghost != [1]:
        return {}
    p = [(k, d) for k, d in m if k in (1, 2)]
    s = [(k - 2, d) for k, d in m if k in (3, 4)]
    if not len(p) == len(s) == 1:
        return {}
    assert p[0][0] == s[0][0] and sum(k == 0 for k, d in m) == 3
    # Fan input moment difference at the left end is 2/5, opposite at
    # the right end. Summing three B placements gives zero by reversal.
    val = 6 * q[p[0][0] - 1] ** 5 * F(2, 5) * F(p[0][1] - s[0][1], 180)
    out = {}
    word(out, (((5, 0),) if (5, 0) in m else ()) + TARGET, val)
    return out


def lin(op, vec):
    out = {}
    for m, c in vec.items():
        plus(out, op[m], c)
    return out


class Reduce:
    def __init__(self):
        self.rows = {}
        self.kernels = []

    def reduce(self, v, w=None):
        u = dict(v)
        coord = {} if w is None else dict(w)
        for pivot, (row, base) in self.rows.items():
            c = u.get(pivot, 0)
            if c:
                plus(u, row, -c)
                plus(coord, base, -c)
        return u, coord

    def insert(self, v, w):
        v, w = self.reduce(v, w)
        if not v:
            self.kernels.append(w)
            return False
        p = min(v)
        a = F(1, v[p])
        self.rows[p] = (
            {k: a * c for k, c in v.items()},
            {k: a * c for k, c in w.items()},
        )
        return True

    def solve(self, w):
        residue, opposite = self.reduce(w)
        assert not residue
        return {m: -c for m, c in opposite.items()}

    def __len__(self):
        return len(self.rows)


def fmt(m):
    return " ".join("Bxyuvc"[k] + str(d) for k, d in m)


def encode(u):
    return {fmt(m): str(c) for m, c in sorted(u.items())}


def wedge_c0(u):
    ans = {}
    for m, c in u.items():
        word(ans, ((5, 0),) + m, c)
    return ans


def quotient(sectors, q):
    # Classical level one after eliminating B and Q0(B).
    bases = defaultdict(list)
    for sec, words in sectors.items():
        for m in words:
            if all(1 <= k <= 4 for k, d in m):
                bases[sec[0]].append(m)
    images = {}
    ranks = defaultdict(int)
    for r, words in bases.items():
        mat = Reduce()
        for m in words:
            out = {}
            for a, v in classical(m, q).items():
                assert a[-1][0] == 5 and a[-1][1] > 0
                j = a[-1][1] - 1
                for i in (1, 2):
                    for l in range(j + 1):
                        word(
                            out,
                            a[:-1] + ((i + 2, l), (i, j - l)),
                            v * q[i - 1] * comb(j, l),
                        )
            images[m] = out
            mat.insert(out, {m: 1})
        ranks[r] = len(mat)
    for u in images.values():
        assert not lin(images, u)
    return {r: len(bases[r]) - ranks[r] - ranks[r - 1] for r in range(6)}


def test(q):
    sectors = basis()
    mat = {}
    Q = {}
    Q2 = {}
    for sec, mset in sectors.items():
        mat[sec] = Reduce()
        for m in mset:
            Q[m] = classical(m, q)
            Q2[m] = two(m, q)
            mat[sec].insert(Q[m], {m: 1})
    H = {}
    E = {}
    for (r, a), d in mat.items():
        co = Reduce()
        for m in sectors.get((r - 1, a), []):
            co.insert(Q[m], {})
        H[r, a] = [w for w in d.kernels if co.insert(w, {})]
        E[r, a] = len(H[r, a])
    for m in Q:
        assert not lin(Q, Q[m])
        assert not plus(lin(Q, Q2[m]), lin(Q2, Q[m]))
    ranks = {}
    for (r, a), classes in H.items():
        target = mat.get((r, a - 2), Reduce())
        co = Reduce()
        for w in classes:
            small = target.reduce(lin(Q2, w))[0]
            assert not mat.get((r + 1, a - 4), Reduce()).reduce(lin(Q2, small))[0]
            co.insert(small, {})
        if len(co):
            ranks[r, a] = len(co)
            E[r, a] -= len(co)
            E[r + 1, a - 2] -= len(co)
    assert len(H[2, 4]) == 1 and E[2, 4] == 1 and E[3, 0] == 1
    assert sectors[3, 0] == [TARGET]
    assert not ranks.get((1, 6)) and not ranks.get((2, 2))
    # All lifts x and w with Qx=0, Q2x=Qw, via a single joined matrix.
    fourth = {m: four(m, q) for m in sectors[2, 4]}
    block = Reduce()
    for m in sectors[2, 2]:
        block.insert({(1, j): -c for j, c in Q[m].items()}, {(1, m): 1})
    for m in sectors[2, 4]:
        col = {(0, j): c for j, c in Q[m].items()}
        col.update({(1, j): c for j, c in Q2[m].items()})
        block.insert(col, {(0, m): 1})

    def split(w, j):
        return {m: c for (k, m), c in w.items() if k == j}

    def action(x, w):
        return plus(lin(fourth, x), lin(Q2, w), -1)

    for m in sectors[1, 4]:
        assert not action(Q[m], {j: -c for j, c in Q2[m].items()})
    for w in mat[2, 2].kernels:
        assert not lin(Q2, w)
    assert len(block.kernels) == len(mat[2, 2].kernels) + len(mat[2, 4].kernels)
    for b in block.kernels:
        x, w = split(b, 0), split(b, 1)
        assert not lin(Q, x)
        assert not plus(lin(Q2, x), lin(Q, w), -1)
        if not mat[1, 4].reduce(x)[0]:
            assert not action(x, w)
    x = H[2, 4][0]
    w = mat[2, 2].solve(lin(Q2, x))
    direct, correction = lin(fourth, x), lin(Q2, w)
    value = action(x, w)
    assert value.keys() == {TARGET}
    assert encode(x) == {
        "B0 B0 B0 x1 u0 c1": "-1/3",
        "B0 B0 B0 y1 v0 c1": "1/3",
        "B0 B0 x1 y1 u0 v0": "1",
    }
    assert direct[TARGET] == F(q[1] ** 5 - 1, 225)
    assert value[TARGET] == {2: F(-45, 4), -2: F(-35, 4), 3: F(-1120, 9)}[q[1]]
    assert [s for s in E if E[s] and s[1] >= 4] == [(2, 4)]
    final = quotient(sectors, q)
    relative = {r: sum(E.get((r, a), 0) for a in range(7)) for r in range(6)}
    assert all(relative[r] - int(r in (2, 3)) == final[r] for r in relative)
    assert E.get((1, 4), 0) == 0 and E.get((3, 4), 0) == 0
    assert E[2, 0] == 2 and E.get((4, 0), 0) == 0
    all_m = set(sum(basis(True).values(), []))
    assert set(Q).union(next(iter(wedge_c0({m: 1}))) for m in Q) == all_m
    for m in Q:
        u, sg = next(iter(wedge_c0({m: 1}).items()))
        assert plus(wedge_c0(Q[m]), classical(u, q), sg) == {}
        assert plus(wedge_c0(Q2[m]), two(u, q), sg) == {}
        if m in fourth:
            assert plus(wedge_c0(fourth[m]), four(u, q), sg) == {}
    return dict(
        charges=list(q),
        relative_columns=len(Q),
        absolute_columns=len(all_m),
        table=[
            list(s) + [len(sectors[s]), len(mat[s]), len(H[s]), ranks.get(s, 0), E[s]]
            for s in sorted(mat)
        ],
        fourth_columns={fmt(m): encode(v) for m, v in sorted(fourth.items())},
        classical_witness=encode(x),
        first_correction=encode(w),
        Q4=encode(direct),
        Q2correction=encode(correction),
        d4=encode(value),
        E3_relative=relative,
        nonzero_level_relative=final,
        lift_dimension=len(block.kernels),
        closed_corrections=len(mat[2, 2].kernels),
        source_boundaries=len(mat[1, 4]),
    )


if __name__ == "__main__":
    wick_check()
    assert dict(((a, b), c) for a, b, c in fan(1, 0, 0)) == {
        (2, 1): F(1, 5),
        (1, 2): F(1, 30),
    }
    assert tad(1, 0) == F(1, 6)
    print(json.dumps([test((1, q)) for q in (2, -2, 3)], indent=2))
