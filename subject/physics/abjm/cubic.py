"""Direct expansion of zero-flux ABJM traces at x^3. No index input."""

from collections import Counter
from itertools import product, combinations_with_replacement

from relations import rank


A, B = (0, 1), (2, 3)


def scalar_traces(length):
    return sorted(
        {
            min(w[h:] + w[:h] for h in range(0, length, 2))
            for w in product(*([A, B] * (length // 2)))
        }
    )


def even():
    two, four, six = (scalar_traces(j) for j in [2, 4, 6])
    return [
        *((t,) for t in six),
        *product(two, four),
        *combinations_with_replacement(two, 3),
    ]


def odd():
    for direct, other in ((A, B), (B, A)):
        for i, j, p, last in product(direct, direct, other, direct):
            yield ((4 + i, j, p, last),)
            yield ((4 + i, j), (p, last))


def expand(words, n, diagonal=False):
    # Ordered values for a single odd entry. Literal trace contractions.
    entries = Counter({(): 1})
    for w in words:
        partial = Counter()
        for assignment in product(range(n), repeat=1 if diagonal else len(w)):
            labels = assignment * len(w) if diagonal else assignment
            v = tuple(
                sorted(
                    (x * n + labels[i]) * n + labels[(i + 1) % len(w)]
                    for i, x in enumerate(w)
                )
            )
            partial[v] += 1
        out = Counter()
        for u, a in entries.items():
            for v, b in partial.items():
                out[tuple(sorted(u + v))] += a * b
        entries = out
    return entries


def clean(c):
    return {k: v for k, v in c.items() if v}


def add(c, scale, extra):
    for k, v in extra.items():
        c[k] += scale * v


def gradient(odd_letter):
    # Q psi in units 4 pi i/k, using BSVZ's doublet labels.
    i = odd_letter - 4
    (p, q), s = (B, 1) if i in A else (A, -1)
    return {(p, i, q): s, (q, i, p): -s}


def variation(words, n):
    (letter, *rest), *other = words
    out = Counter()
    for w, sign in gradient(letter).items():
        add(out, sign, expand((w + tuple(rest), *other), n))
    return clean(out)


def boundary(i, p):
    # Q Tr(psi^A_i psi^B_p) in the same units. Rotate the one odd entry first.
    out = Counter()
    for w, s in gradient(4 + i).items():
        out[(4 + p, *w),] += s
    for w, s in gradient(4 + p).items():
        out[(4 + i, *w),] -= s
    return out


def derivative(i, p):
    # Q Tr(B_p D A_i) in units 4 pi/k, from the four brackets of (2.14).
    out = Counter()
    for r, s, sign in [(0, 1, 1), (1, 0, -1)]:
        out[(4 + s, i, p, r),] += sign
        out[(4 + s, r, p, i),] -= sign
        out[(6 + r, 2 + s, i, p),] += sign
        out[(6 + r, p, i, 2 + s),] -= sign
    return clean(out)


def fortuitous(i, p):
    # Four times the operator of BSVZ (4.28)
    out = Counter()
    for r, s, sign in [(0, 1, 1), (1, 0, -1)]:
        out[(4 + r, s, p, i),] += 4 * sign
        out[(6 + r, 2 + s, i, p),] += 4 * sign
        out[(4 + r, s), (p, i)] -= 3 * sign
        out[(6 + r, 2 + s), (i, p)] -= 3 * sign
    return out


def check():
    for i, p in product(A, B):
        assert derivative(i, p) == {w: -s for w, s in boundary(i, p).items()}
    print("all four derivative variations equal i times the paired fermion variations")
    for n in range(1, 4):
        dim_s = rank(expand(w, n) for w in even())
        dim_d = rank(expand(w, n, True) for w in even())
        assert dim_s == [16, 60, 84][n - 1]
        assert dim_d == [16, 52, 72][n - 1]

        words = list(odd())
        full = {w: expand(w, n) for w in words}
        diag = {w: expand(w, n, True) for w in words}
        q = {w: variation(w, n) for w in words}
        dim = rank(full.values())
        r = rank(q.values())
        d = rank(diag.values())
        # Rank of Q on kernel of diagonal restriction, by stacked columns
        joint = rank(
            {
                **{(0, *k): v for k, v in diag[w].items()},
                **{(1, *k): v for k, v in q[w].items()},
            }
            for w in words
        )
        assert dim == (24 if n == 1 else 64)
        assert r == dim_s - dim_d
        assert d == (24 if n == 1 else 56)
        assert joint - d == (0 if n == 1 else 4)

        def combine(op, table):
            out = Counter()
            for w, s in op.items():
                add(out, s, table[w])
            return clean(out)

        b = [boundary(i, p) for i, p in product(A, B)]
        assert all(not combine(v, q) and not combine(v, diag) for v in b)
        rb = rank(combine(v, full) for v in b)
        assert rb == dim - joint == (0 if n == 1 else 4)
        f = [fortuitous(i, p) for i, p in product(A, B)]
        assert rank(combine(v, diag) for v in f) == 4
        rf = rank(combine(v, q) for v in f)
        assert rf == (4 if n == 3 else 0)
        print(
            "N",
            n,
            "scalars",
            dim_s,
            "->",
            dim_d,
            "one-odd",
            dim,
            "diagonal",
            d,
            "Q",
            r,
            "Q on kernel",
            joint - d,
            "exact",
            rb,
            "H",
            dim - r - rb,
            "Q on (4.28)",
            rf,
        )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Replay requires assertions")
    check()
