"""Highest spatial coefficients, shared across colour assignments."""

from collections import Counter
from functools import cache, lru_cache
from itertools import combinations, combinations_with_replacement, product

from secondary_bounds import s

R = s.rect


def patterns(w):
    us = [
        list(combinations_with_replacement(s.mark(*v), t))
        for v, t in sorted(Counter(w).items())
    ]
    for h0 in product(*us):
        labels = tuple(sorted(sum(h0, ())))
        if any(
            k == 0 and s.odd[a] and t > 1
            for a, t in Counter(labels).items()
            for k in [a // 64]
        ):
            continue
        bands = tuple(
            sorted(
                (a // 64, t, s.odd[a] if t > 1 else 0, a)
                for a, t in Counter(labels).items()
            )
        )
        ptn = tuple((k, t, d) for k, t, d, a in bands if k)
        vals = tuple(a for k, t, d, a in bands for _ in range(t))
        yield labels, ptn, vals


@cache
def options(k, t, d):
    seq = tuple(sum(1 << i for i in c) for c in combinations(range(5), k))
    return tuple(
        (ms, tuple(sum(int(i >> j & 1) for i in ms) for j in range(5)))
        for ms in (combinations if d else combinations_with_replacement)(sorted(seq), t)
    )


@cache
def columns(ptn, mu):
    if not ptn:
        return ((),) if not any(mu) else ()
    return tuple(
        x + w
        for w, a in options(*ptn[-1])
        if min(q := tuple(i - j for i, j in zip(mu, a))) >= 0
        for x in columns(ptn[:-1], q)
    )


@cache
def solve(ptn, mu, gaps):
    # artificial labels ordered by band matching parity, spatial operations only.
    hall = tuple(
        z
        for i, (k, t, d) in enumerate(ptn)
        for z in [8 * i + (2 if d != R.odd[8 * i] else 0)] * t
    )
    assert all(
        R.odd[j] == d
        for j, (k, t, d) in zip(
            [
                8 * i + (2 if d != R.odd[8 * i] else 0)
                for i, (k, t, d) in enumerate(ptn)
            ],
            ptn,
        )
    )
    L = columns(ptn, mu)
    T = [tuple(32 * i + b for i, b in zip(hall, m)) for m in L]
    return [
        (L[j], [(L[i], a) for i, a in v.items()])
        for j, v in R.nullspace(R.highcols(T, gaps))
    ]


@lru_cache(12)
def highest(b, w, mu, gaps):
    assert b == 0
    out = []
    for labels, ptn, vals in patterns(w):
        B = solve(ptn, mu, gaps)
        if not B:
            continue
        k = sum(a // 64 == 0 for a in labels)
        ix = sorted(range(len(labels)), key=lambda i: vals[i])
        head = tuple(32 * t for t in labels[:k])
        rest = tuple((32 * t, i - k) for i, t in zip(ix[k:], labels[k:]))

        def move(m, head=head, rest=rest):
            return head + tuple(v + m[i] for v, i in rest)

        total = sum(s.weight[h] for h in labels)
        assert total % 2 == 0
        for p, f in B:
            out.append((move(p), {move(m): a for m, a in f}, total // 2))
    return out


R.highest = highest
