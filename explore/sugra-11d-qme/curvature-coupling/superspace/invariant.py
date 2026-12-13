"""The eleven spinor quadrics, their affine chart, and the anomaly polynomial."""

from collections import Counter, defaultdict
from itertools import combinations, product
import json
from math import gcd
from pathlib import Path
import runpy

fock = runpy.run_path(str(Path(__file__).resolve().parents[1] / "linear/zero.py"))
D, S, cliff, pair, metric, rank, sign = (
    fock[k] for k in ("D", "S", "cliff", "pair", "metric", "rank", "sign")
)


def relations():
    for i in D:
        q = Counter()
        for p in S:
            k, c = cliff((i,), p)
            q[tuple(sorted((p, 31 - k)))] += c * pair(31 - k)
        yield normalize(q)


def normalize(f):
    f = {m: c for m, c in f.items() if c}
    if not f:
        return f
    h = gcd(*f.values()) * (1 if f[max(f)] > 0 else -1)
    return {m: c // h for m, c in f.items()}


def divide(m, n):
    if len(m) < len(n):
        return None
    a = list(m)
    for i in n:
        if i not in a:
            return None
        a.remove(i)
    return tuple(a)


def common(m, n):
    a = list(n)
    for i in m:
        if i in a:
            a.remove(i)
    return tuple(sorted(m + tuple(a)))


def add(r, f, m, a):
    for n, b in f.items():
        k = tuple(sorted(m + n))
        x = r.get(k, 0) + a * b
        if x:
            r[k] = x
        else:
            r.pop(k, None)


def reduce_head(r, gb):
    while r:
        t = max(r)
        for n, f in gb:
            m = divide(t, n)
            if m is not None:
                c = r[t]
                if f[n] != 1:
                    r = {k: f[n] * z for k, z in r.items()}
                add(r, f, m, -c)
                break
        else:
            break
    return normalize(r)


def groebner():
    """Full integral S-pair test in homogeneous reverse lex order, x0 last."""
    p = (
        0,
        27,
        29,
        18,
        12,
        16,
        6,
        11,
        15,
        26,
        19,
        2,
        17,
        1,
        4,
        10,
        21,
        20,
        14,
        23,
        25,
        30,
        28,
        8,
        13,
        3,
        7,
        24,
        31,
        22,
        5,
        9,
    )
    assert sorted(p) == list(S)
    gb = []
    pool = []
    for q in relations():
        q = {tuple(sorted((p[a], p[b]))): c for (a, b), c in q.items()}
        gb.append((max(q), q))
    assert len(set(n for n, g in gb)) == 11

    def pairs(j):
        n = gb[j][0]
        for i in range(j):
            m = gb[i][0]
            if not set(m).isdisjoint(n):
                t = common(m, n)
                pool.append((len(t), i, j, t))

    for j in range(len(gb)):
        pairs(j)
    processed = 0
    while pool:
        item = min(pool)
        pool.remove(item)
        _, i, j, t = item
        m, f = gb[i]
        n, g = gb[j]
        r = {}
        add(r, f, divide(t, m), g[n])
        add(r, g, divide(t, n), -f[m])
        h = reduce_head(r, gb)
        processed += 1
        if h:
            gb.append((max(h), h))
            pairs(len(gb) - 1)
    assert all(0 not in n and len(set(n)) == len(n) for n, g in gb)
    return dict(
        degrees=sorted(Counter(len(n) for n, g in gb).items()),
        pairs=processed,
        max_terms=max(len(g) for n, g in gb),
        max_coefficient=max(abs(c) for n, g in gb for c in g.values()),
    )


# Exterior Clifford words, with normalization 1/(word length)!.
def blade(w, p):
    if len(set(w)) < len(w):
        return 0, 0
    matches = [i for i in range(5) if i in w and i + 5 in w]
    a = tuple(x for i in matches for x in (i, i + 5))
    b = tuple(i for i in w if i not in a)
    h = sign(w) * sign(a + b)
    for i in matches:
        h *= 1 if p >> i & 1 else -1
    k, c = cliff(b, p)
    return k, h * c


lam = (0, 7)


def bilinear(w):
    u = 0
    for p in lam:
        k, c = blade(w, p)
        if 31 - k in lam:
            u += pair(31 - k) * c
    return u


def column(w):
    c = Counter()
    for p in lam:
        k, m = blade(w, p)
        c[k] += m
    return c


def spinor_chart():
    # Remove exterior degrees 1,2 by unipotents. Check the six remaining
    # linear equations and the five dual Pluecker equations on degree three.
    f = list(relations())
    indices = tuple(i for i in S if i.bit_count() not in (1, 2))
    f = [
        normalize({(i, j): c for (i, j), c in g.items() if i in indices and j in indices})
        for g in f
    ]
    for i in range(5):
        assert f[i] == {(0, 31 - (1 << i)): 1}

        def t(a, b):
            idx = 31 - (1 << a) - (1 << b)
            return idx, sign([a, b] + [j for j in range(5) if idx >> j & 1])

        a, b, c, d = (j for j in range(5) if j != i)
        r = {}
        for j, k, l in [(b, c, d), (c, d, b), (d, b, c)]:
            m, h = t(a, j)
            n, u = t(k, l)
            r[tuple(sorted((m, n)))] = h * u
        assert f[i + 5] == normalize(r)
    assert f[-1] == {(0, 31): 1}
    assert not any(bilinear((i,)) for i in D)
    # Spin orbit tangent and vector annihilator.
    orbit = rank([column(w) for w in combinations(D, 2)])
    annih = 11 - rank([column((i,)) for i in D])
    assert (orbit, annih) == (23, 2)
    return dict(pluecker=5, linear=6, affine_orbit=orbit, annihilator=annih)


# Curvature, using the null frame (0..4, 5..9, 10).
U = (0, 1, 2, 5, 6, 7, 10)
L = (8, 9)


def curvature(F, a, b):
    w = (metric(a), b)  # raised first index
    x = 0
    for c, d in combinations(F, 2):
        s = (c, d) + w
        if set(s) == set(F):
            x += 2 * sign(s) * bilinear((metric(c), metric(d)))
    y = bilinear(w + tuple(map(metric, F)))
    return x + y


def sparse_product(a, b):
    out = defaultdict(Counter)
    for (i, j), p in a.items():
        for k in U:
            for m, v in p.items():
                for n, w in b.get((j, k), {}).items():
                    out[i, k][tuple(sorted(m + n))] += v * w
    return {ij: q for ij, p in out.items() if (q := {m: z for m, z in p.items() if z})}


def trace(a):
    t = Counter()
    for i in U:
        t.update(a.get((i, i), {}))
    return {m: z for m, z in t.items() if z}


def anomaly():
    t = {(i, j): bilinear((metric(i), metric(j))) for i, j in combinations(D, 2)}
    assert [m for m, z in t.items() if z] == [L]
    all_words = [w for w in combinations(D, 6) if bilinear(w)]
    assert all(3 in w and 4 in w and 8 not in w and 9 not in w for w in all_words)
    r = defaultdict(Counter)
    blocks = []
    for F in combinations(D, 4):
        # All 330 choices of exterior basis element, all 121 entries.
        values = {(a, b): v for a, b in product(D, repeat=2) if (v := curvature(F, a, b))}
        assert all(
            i not in L and (metric(i), metric(j)) in values and values[metric(i), metric(j)] == -v
            for (j, i), v in values.items()
        )
        sub = {k: v for k, v in values.items() if set(k) <= set(U)}
        if not sub:
            continue
        assert set(L) <= set(F) and set(F) - set(L) <= set(U)
        action = Counter()
        for (a, b), z in sub.items():
            r[a, b][len(blocks),] = z
            for i, c in column((a, metric(b))).items():
                action[i] += z * c
        assert not any(action.values())
        blocks.append(sub)
    assert len(blocks) == 21 and rank(blocks) == 14
    action_rank = rank([column((a, b)) for a, b in combinations(U, 2)])
    assert action_rank == 7
    r2 = sparse_product(r, r)
    tr2 = trace(r2)
    tr4 = trace(sparse_product(r2, r2))
    tr22 = Counter()
    for m, u in tr2.items():
        for n, v in tr2.items():
            tr22[tuple(sorted(m + n))] += u * v
    assert tr4 and {m: x for m, x in tr22.items() if x} == {m: 4 * x for m, x in tr4.items()}
    return dict(
        two_form=t[L],
        nonzero_six_form_components=len(all_words),
        flux_basis=330,
        contributing=len(blocks),
        image_rank=rank(blocks),
        spin_action_rank=action_rank,
        tr2_terms=len(tr2),
        tr4_terms=len(tr4),
        nonzero_quartic_coefficient=list(sorted(tr4.items())[0]),
        difference_terms=0,
    )


if __name__ == "__main__":
    fock["clifford_tests"]()
    print(json.dumps(dict(groebner=groebner(), chart=spinor_chart(), anomaly=anomaly()), indent=2))
