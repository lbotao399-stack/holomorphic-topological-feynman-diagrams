"""Degree-three two-loop ranks on the two simple-pole presentations."""

from functools import cache
import json

from flint import fmpq_poly as P
from pure_bound import apply, plus, add

b = P([0, 1])
one = P([1])


@cache
def scalars(first, second, n):
    """Positive scalar jets, symmetric within each species."""

    def go(i, j, weight, start):
        if i + j == 0:
            if not weight:
                yield ()
            return
        f = 1 if i else 2
        for r in range(start, weight - i - j + 2):
            for rest in go(i - (f == 1), j - (f == 2), weight - r, 1 if i == 1 else r):
                yield ((f, r),) + rest

    return list(go(first, second, n, 1))


def basis(a, n, source):
    """Vary the odd letter, positive B slots, and extra pole orders."""
    for kind in (3, 4, 5):
        ghost = kind == 5
        for d in range(int(ghost), n):
            if source and not ghost and d != 1:
                continue
            shapes = [((), 0)]
            if ghost:
                shapes.append(((), 1))
                if source:
                    shapes.append(((2,), 0))
                else:
                    shapes.extend([((r,), 0) for r in range(1, n - d - 1)])
                    shapes.extend([((), 2), ((2,), 1), ((2, 2), 0)])
            elif not source and d == 1:
                shapes.extend([((2,), 0), ((), 1)])
            for slots, extra in shapes:
                for x in range(extra + 1):
                    y = extra - x
                    for w in scalars(
                        1 + x + (kind == 3), 1 + y + (kind == 4), n - d - sum(slots)
                    ):
                        yield ((0, 0),) * (a - int(not ghost) - len(slots)) + tuple(
                            (0, r) for r in slots
                        ) + w + ((kind, d),)


def poles(m):
    """Constant scalar exponents, determined by the two flavour gradings."""
    return tuple(
        sum(i == l + 2 for i, d in m) - sum(i == l for i, d in m) for l in (1, 2)
    )


def op(m, q, two):
    z = apply({m: 1}, q, "two" if two else "classical")
    if two:
        # A fan consumes at most one scalar. Keep only paths that consume
        # the extra dummy p_i and multiply by the negative pole exponent.
        for i, e in enumerate(poles(m), 1):
            act = apply({tuple(sorted(m + ((i, 0),))): 1}, q, "two")
            plus(z, {t: c for t, c in act.items() if (i, 0) not in t}, e)
    out = {}
    for t, c in z.items():
        w = tuple(u for u in t if u[0] not in (1, 2) or u[1])
        if max(poles(w)) < 0:
            add(out, w, c)
    return out


@cache
def family(m, two=False):
    # Each term is linear (D) or a pure charge cube (Q_2).
    A = op(m, (1, 0), two)
    B = op(m, (0, 1), two)
    return {
        k: P([A.get(k, 0)] + ([0, 0] if two else []) + [B.get(k, 0)])
        for k in sorted(set(A) | set(B))
    }


def block(words, key, combined=False):
    return [
        {(key, j): c for j, c in family(m).items()}
        | ({(0, j): c for j, c in family(m, True).items()} if combined else {})
        for m in words
    ]


def attempt(n, order=0, modulus=None, extra=()):
    """Clear contents over Q[b], or work over the field Q[b]/modulus."""
    tab = {}
    factors = set()

    def record(f):
        if f.degree() > 0:
            factors.add(tuple((f / f[f.degree()]).coeffs()))

    def priority(k):
        key, m = k
        tie = tuple((-d, i) for i, d in m) if order else ()
        return (
            key,
            sum(i in (3, 4) for i, d in m),
            sum(d for i, d in m if i == 0),
            tie,
            m,
        )

    def generic(v):
        while v:
            k = max(v, key=priority)
            if k not in tab:
                tab[k] = v
                record(v[k])
                return
            u = tab[k]
            r = u[k].gcd(v[k])
            a = u[k] // r
            c = v[k] // r
            v = {j: d * a for j, d in v.items()}
            for j, d in u.items():
                v[j] = v.get(j, P()) - d * c
                if not v[j]:
                    del v[j]
            if v:
                g = next(iter(v.values()))
                for d in v.values():
                    g = g.gcd(d)
                    if not g.degree():
                        break
                record(g)
                v = {j: d // g for j, d in v.items()}
                t = next(iter(v.values()))
                v = {j: d / t[t.degree()] for j, d in v.items()}

    def special(v):
        v = {j: c % modulus for j, c in v.items() if c % modulus}
        while v:
            k = max(v, key=priority)
            if k not in tab:
                tab[k] = v
                return
            u = tab[k]
            g, r, _ = u[k].xgcd(modulus)
            assert g == one
            t = -(v[k] * r) % modulus
            for j, c in u.items():
                v[j] = (v.get(j, P()) + t * c) % modulus
                if not v[j]:
                    del v[j]

    def run(vs):
        for v in sorted(vs[::-1] if order else vs, key=len):
            if modulus is None:
                generic(v)
            else:
                special(v)

    A = list(basis(6, n, True))
    B = list(basis(4, n + 2, False))
    run(block(B, 0))
    target = len(tab)
    run(block(A, 1))
    diagonal = len(tab)
    tab = {k: v for k, v in tab.items() if k[0] == 0}
    run(block(A, 1, True))
    combined = len(tab)
    run(extra)
    extension = (
        {"extended_rank": len(tab), "extension": len(tab) - combined} if extra else {}
    )
    f = one
    for g in factors:
        u = P(list(g))
        f = (f // f.gcd(u)) * u
    return f, dict(
        source=len(A),
        target=len(B),
        target_rank=target,
        diagonal_rank=diagonal,
        combined_rank=combined,
        image=combined - diagonal,
        **extension,
    )


def trial(n):
    f, first = attempt(n)
    g, second = attempt(n, 1)
    assert first == second
    h = f.gcd(g)
    # Swapping species carries b to 1/b. Only common reciprocal factors need further tests.
    h = h.gcd(P(h.coeffs()[::-1]))
    tests = {}
    for p, _ in h.factor()[1]:
        if p in (b, b + 1, b - 1):
            continue
        if p == 2 * b + 1:
            continue
        assert p in (b + 2, b * b + 1, b * b + 4 * b + 1)
        tests[str(p)] = attempt(n, modulus=p)[1]
        if p == b * b + 1:
            continue
        assert tests[str(p)]["image"] == first["image"] + int(n == 7 and p == b + 2)
    assert str(b + 2) in tests
    assert first["image"] == n - 5
    return dict(
        n=n, generic=first, reciprocal_factors=str(h.factor()[1]), special=tests
    )


if __name__ == "__main__":
    out = dict(uniform=[trial(n) for n in (7, 8)], direct=[])
    for n, q in [(6, 2), (6, -2), (9, -2), (10, -2)]:
        row = attempt(n, modulus=b - q)[1]
        assert row["image"] == (0 if n == 6 else 3)
        out["direct"].append(dict(n=n, b=q, **row))
    print(json.dumps(out, indent=2))
