"""Algebraic linearized minimal supergravity twist and graded character test."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
import json
import runpy

D = range(11)
S = range(32)
top = 31
metric = lambda i: (i + 5) % 10 if i != 10 else 10


def sign(w):
    return (-1) ** sum(i > j for a, i in enumerate(w) for j in w[a + 1 :])


@lru_cache(None)
def cliff(word, state):
    z = 1
    for i in reversed(word):
        if i == 10:
            z *= (-1) ** state.bit_count()
            continue
        j = 1 << (i % 5)
        if bool(state & j) == (i < 5):
            return 0, 0
        z *= (-1) ** (state & (j - 1)).bit_count()
        if i >= 5:
            z *= 2
        state ^= j
    return state, z


def pair(i):
    # The coefficient of Omega in <i,complement(i)>.
    return (-1) ** sum(j + 1 for j in range(5) if i >> j & 1)


def clifford_tests():
    for i, j, k in product(D, D, S):
        v = Counter()
        for w in ((i, j), (j, i)):
            l, s = cliff(w, k)
            v[l] += s
        v[k] -= 2 * (metric(i) == j)
        assert not any(v.values())
        a, m = cliff((i,), k)
        if m:
            b, n = cliff((i,), top - a)
            assert b == top - k and m * pair(a) + n * pair(k) == 0
        assert pair(k) == -pair(top - k)


def matrix_entries(rows):
    return {(a, b): z for a, x in rows.items() for b, z in x.items() if z}


def rank(rows):
    pivots = {}
    for r in rows:
        c = {i: Fraction(z) for i, z in r.items() if z}
        while c:
            i = min(c)
            if i not in pivots:
                pivots[i] = {k: z / c[i] for k, z in c.items()}
                break
            y = c[i]
            for j, z in pivots[i].items():
                v = c.get(j, 0) - y * z
                if v:
                    c[j] = v
                else:
                    c.pop(j, None)
    return len(pivots)


def product_zero(a, b):
    for row in a.values():
        x = Counter()
        for j, z in row.items():
            if z:
                for k, w in b.get(j, {}).items():
                    x[k] += z * w
        assert not any(x.values())


def bilinear():
    J = defaultdict(Counter)
    B = defaultdict(Counter)
    L = defaultdict(Counter)
    for r in (1, 2):
        for indices in combinations(D, r):
            for seq in permutations(indices):
                i, v = cliff(seq, 0)
                J[indices][top - i] += sign(seq) * v * pair(i)
    for mu, nu in product(D, repeat=2):
        i, v = cliff((mu,), 0)
        if not v:
            continue
        w = v * pair(i)
        k = (nu, top - i)
        B["g", tuple(sorted((mu, nu)))][k] += w
        # Spinor shift after the antisymmetric vielbein and Lorentz ghost cancel.
        for a, b in ((mu, nu), (nu, mu)):
            s, m = cliff((metric(a), metric(b)), 0)
            if m and mu != nu:
                L[s][k] += m * w * (1 if a == mu else -1)
    for tri in combinations(D, 3):
        for a, b, c in permutations(tri):
            i, v = cliff((a, b), 0)
            B["C", tri][c, top - i] += sign((a, b, c)) * v * pair(i)
    return J, B, L


def opening():
    # Five-form term of Michishita (3.21), omitting the overall scalar.
    M = defaultdict(Counter)

    def add(mu, nu, word, factor):
        for j in S:
            i, v = cliff(word, top - j)
            if v:
                M[mu, i][nu, j] += v * factor * pair(top - j)

    for p in permutations(range(5)):
        a, b, *c = p
        eps = sign(p)
        g = tuple(metric(i) for i in p)
        add(a, b, g[2:], -144 * eps)
        for mu in D:
            add(a, mu, g[1:] + (mu,), -12 * eps)
            add(mu, a, (mu,) + g[1:], -12 * eps)
            for nu in D:
                add(mu, nu, (mu,) + g + (nu,), eps)
    return M


def label(m, q, u):
    return m, q, tuple(v - u[-1] for v in u)


def dual(data):
    m, q, u = data
    return label(3 - m, -5 - q, tuple(-a for a in u))


def signed(i):
    return tuple((i == j + 5) - (i == j) for j in range(5))


def jets(m, gamma, indices=(), state=None):
    # gamma denotes ghost number before twisting. All labels for lower
    # spacetime slots are in the ordered frame dz,dy,dt.
    x = [sum(signed(i)[j] for i in indices) for j in range(5)]
    if state is not None:
        x = [a + (state >> j & 1) for j, a in enumerate(x)]
    return label(m, 2 * sum(x) + 5 * gamma - 5 * (state is not None), x)


def twisted():
    target = Counter()
    for base, m, q in [("vector", -1, 7), ("density", 0, 0), ("gamma", -2, 8), ("beta", -3, 15)]:
        axes = range(5) if base in ("vector", "gamma") else [None]
        for slot, r, t in product(axes, S, (0, 1)):
            k = r.bit_count()
            u = [(r >> i & 1) + (slot == i) * (1 if base == "vector" else -1) for i in range(5)]
            target[label(m + k + t, q - 3 * k - 5 * t, u)] += 1
    return target


def profile(name):
    if name[0] in ("g", "C"):
        return jets(0, 0, name[1])
    return jets(-1, 1, name)


def psi(idx):
    return jets(1, 0, [idx[0]], idx[1])


def remove(char, mat, source, target, paired):
    # Split the algebraic maps by every mass, scalar and SU(5) weight.
    blocks = defaultdict(list)
    for r, row in mat.items():
        a = target(r)
        b = label(a[0] + 1, a[1] + 5, a[2])
        assert all(source(k) == b for k, x in row.items() if x)
        blocks[a].append(row)
    occupied = Counter()
    for a, rows in blocks.items():
        n = rank(rows)
        if not n:
            continue
        b = label(a[0] + 1, a[1] + 5, a[2])
        for k in (a, b):
            char[k] -= n
            if paired:
                char[dual(k)] -= n
        occupied[a[1]] += n
    assert all(z >= 0 for z in char.values())
    assert sum(occupied.values()) == rank(mat.values())
    return sorted(occupied.items())


def check():
    clifford_tests()
    J, B, L = bilinear()
    M = opening()
    Z = matrix_entries(M)
    assert all(Z.get((j, i)) == v for (i, j), v in Z.items())
    product_zero(B, M)
    product_zero(L, M)
    product_zero(J, L)
    ranks = list(map(lambda A: rank(A.values()), (J, B, L, M)))
    assert ranks == [16, 121, 6, 35]
    assert rank(list(B.values()) + list(L.values())) == 121
    assert rank(list(L.values()) + [x for k, x in B.items() if k[0] == "g"]) == rank(
        [x for k, x in B.items() if k[0] == "g"]
    )
    assert len(Z) == 116
    physical = runpy.run_path(str(Path(__file__).resolve().parents[1] / "walker/cubic.py"))[
        "physical"
    ]
    char = Counter(label(m, q, w) for _, m, q, w in physical())
    assert sum(char.values()) == 1386
    blocks = dict(
        ghost=remove(char, J, lambda s: jets(0, 1, (), s), profile, True),
        boson=remove(char, B, psi, profile, True),
        open=remove(char, M, lambda k: dual(psi(k)), psi, False),
    )
    want = twisted()
    assert +char == want
    histogram = Counter()
    for (m, q, _), n in want.items():
        histogram[m, q] += n
    return dict(
        ranks_J_B_L_M=ranks,
        open_entries=len(Z),
        rank_by_output_charge=blocks,
        surviving=sum(want.values()),
        distinct_labels=len(want),
        residual_mass2_charge_dimension=[(*p, n) for p, n in sorted(histogram.items())],
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
