"""Independent exact checks of the relative planar rank computation."""

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from itertools import combinations, groupby
from math import comb, factorial
from pathlib import Path
from sys import argv


def sign(perm):
    return (-1) ** sum(a > b for a, b in combinations(perm, 2))


def poly(a, b):
    result = Counter()
    for u, x in a.items():
        for v, y in b.items():
            result[u + v] += x * y
    return result


@cache
def character(d, m):
    return Counter(2 * sum(w) - d * m for w in combinations(range(d + 1), m))


def profiles(r):
    # Build all positive weights by appending distinct cost blocks.
    table = [{} for i in range(r + 3)]
    table[0][()] = Counter({0: 1})
    for c in range(1, r + 3):
        for w in range(r + 2 - c, -1, -1):
            for m in range(1, min(c + 3, (r + 2 - w) // c) + 1):
                for p, ch in table[w].items():
                    table[w + c * m][p + (c + 2,) * m] = poly(ch, character(c + 2, m))
    for t in range(3):
        for p, ch in table[r + t].items():
            z = poly(ch, character(1, t))
            yield (1,) * t + p, (z[0] - z[2], z[0])


@cache
def count_characters():
    # Independently take each individual monomial at most once.
    dp = Counter({(0, 0, 0): 1})
    for d in range(3, 33):
        for j in range(d + 1):
            for (r, n, h), z in list(dp.items()):
                if r + d - 2 <= 30:
                    dp[r + d - 2, n + 1, h + 2 * j - d] += z
    table = {}
    for r in (18, 20, 22, 24, 26, 28):
        for cap in range(3):
            for n in range(19):
                table[r, cap, n] = sum(
                    dp[r + t, n - t, a] - dp[r + t, n - t, a + 2]
                    for t in range(cap + 1)
                    for a in ([1, -1] if t == 1 else [0])
                )
    return table


def check_ranks(base, shapes):
    dim = count_characters()
    for n in range(1, 19):
        assert sum(z[0] for p, z in shapes.items() if len(p) == n) == dim[22, 2, n]
        assert dim[22, 2, n] - dim[22, 1, n] == (dim[24, 0, n - 2] if n >= 2 else 0)
    ranks = {}
    for line in base.read_text().splitlines():
        if not line.startswith("cap "):
            continue
        fields = line.split()
        cap, r, n, a, b, z = map(int, (fields[i] for i in (1, 3, 5, 7, 8, 10)))
        if (r, cap) not in ((22, 2), (22, 1), (24, 0)):
            continue
        assert (a, b) == (dim[r, cap, n], dim[r, cap, n - 1])
        assert z <= min(a, b)
        ranks[r, cap, n] = z
    for r, cap, mult in ((22, 2, 1), (24, 0, 3)):
        d = [dim[r, cap, n] for n in range(19)]
        h = [
            x - ranks.get((r, cap, n), 0) - ranks.get((r, cap, n + 1), 0)
            for n, x in enumerate(d)
        ]
        assert min(h) == 0 and sum(h) == mult
        assert sum((-1) ** n * x for n, x in enumerate(d)) == -mult
        print(
            "weight",
            r,
            "translation cap",
            cap,
            "dimensions",
            d,
            "Euler",
            -mult,
            "homology",
            [(k, v) for k, v in enumerate(h) if v],
        )
    assert dim[22, 1, 9] == ranks[22, 1, 9] + ranks[22, 1, 10]


def without_zeros(c):
    return {k: z for k, z in c.items() if z}


def poisson(x, y):
    d, i = x
    e, j = y
    return (d + e - 2, i + j - 1), i * (e - j) - j * (d - i)


def projected(word):
    # Move ordered test pair to front by a permutation. The sign of the
    # differential on its first two arguments is negative.
    for i, j in combinations(range(len(word)), 2):
        b, c = poisson(word[i], word[j])
        if not c or b[0] in (0, 2):
            continue
        rem = tuple(a for k, a in enumerate(word) if k != i and k != j)
        if b in rem:
            continue
        coeff = -sign((word[i], word[j]) + rem) * c * sign((b,) + rem)
        yield tuple(sorted((b,) + rem)), coeff


def residual(word):
    # Terms which the relative chain relation kills by sl2 coinvariants.
    corr = Counter()
    for i, j in combinations(range(len(word)), 2):
        h, c = poisson(word[i], word[j])
        if not c or h[0] != 2:
            continue
        rem = tuple(a for k, a in enumerate(word) if k != i and k != j)
        for k, a in enumerate(rem):
            b, s = poisson(h, a)
            if not s:
                continue
            tail = rem[:k] + (b,) + rem[k + 1 :]
            if len(set(tail)) < len(tail):
                continue
            corr[tuple(sorted(tail))] += (-1) ** (i + j) * c * s * sign(tail)
    return without_zeros(corr)


def raw_hits(words, hits, deep=False):
    npos = nneg = nonzero = cap = 0
    for i, w in words.items():
        actual = Counter(hits[i])
        check = Counter(projected(w))
        assert check == actual, (i, w, check - actual, actual - check)
        npos += sum(z for (a, c), z in check.items() if c > 0)
        nneg += sum(z for (a, c), z in check.items() if c < 0)
        if w[:2] == ((1, 0), (1, 1)):
            cap += 1
            assert Counter((u[2:], c) for u, c in hits[i] if u[:2] == w[:2]) == Counter(
                projected(w[2:])
            )
        if deep and i % 31 == 0:
            z = Counter()
            for u, c in hits[i]:
                for v, t in projected(u):
                    z[v] += c * t
            assert without_zeros(z) == residual(w)
            nonzero += bool(without_zeros(z))
    print(
        "selected words",
        len(words),
        "raw positive, negative",
        npos,
        nneg,
        "two-translation projections",
        cap,
    )
    if deep:
        print("raw nonzero squares accounted for by the relative relations", nonzero)


def determinant(M):
    # Exact integer Bareiss elimination.
    last = sgn = 1
    for i in range(len(M) - 1):
        j = next((j for j in range(i, len(M)) if M[j][i]), None)
        if j is None:
            return 0
        if j != i:
            sgn *= -1
            M[i], M[j] = M[j], M[i]
        pivot = M[i][i]
        for j in range(i + 1, len(M)):
            for k in range(i + 1, len(M)):
                t = pivot * M[j][k] - M[i][k] * M[j][i]
                assert t % last == 0
                M[j][k] = t // last
        last = pivot
    return sgn * M[-1][-1]


@cache
def shearmap(d, u, v, up):
    # Coefficient of v in an upper or lower unipotent shear of u.
    return determinant(
        [
            [
                comb(d - i, j - i)
                if up and i <= j
                else comb(i, j)
                if not up and i >= j
                else 0
                for j in v
            ]
            for i in u
        ]
    )


def check_fibre(d, m, heads, rows, prime):
    groups = defaultdict(list)
    assert set(rows) == set(combinations(range(d + 1), m))
    for word, (h, values) in rows.items():
        assert h == 2 * sum(word) - m * d and len(values) == len(heads)
        groups[h].append(word)
    for words in groups.values():
        words.sort(key=lambda z: z[::-1])
    col = 0
    for h in range(m * (d + 1 - m), -1, -2):
        targets = groups[h]
        # Highest coefficient kills F(W_{h+2}). Solve these rational
        # equations by full Gauss-Jordan elimination.
        mat = [
            [Fraction(shearmap(d, u, v, False)) for v in targets] for u in groups[h + 2]
        ]
        pivots = {}
        for j in range(len(targets)):
            i = len(pivots)
            loc = next((k for k in range(i, len(mat)) if mat[k][j]), None)
            if loc is None:
                continue
            mat[i], mat[loc] = mat[loc], mat[i]
            pivot = mat[i][j]
            assert pivot.numerator % prime and pivot.denominator % prime
            mat[i] = [z / pivot for z in mat[i]]
            for k in range(len(mat)):
                if k != i and mat[k][j]:
                    mat[k] = [
                        z - mat[k][j] * v for z, v in zip(mat[k], mat[i], strict=True)
                    ]
            pivots[j] = i
        assert len(pivots) == len(mat)
        for j in range(len(targets)):
            if j in pivots:
                continue
            assert heads[col] == h
            covector = [Fraction(k == j) for k in range(len(targets))]
            for k, i in pivots.items():
                covector[k] = -mat[i][j]
            for w, (weight, entries) in rows.items():
                val = 0
                if -h <= weight <= h:
                    val = sum(
                        shearmap(d, w, u, True) * x
                        for x, u in zip(covector, targets, strict=True)
                    )
                assert val.denominator % prime
                assert (
                    val.numerator * pow(val.denominator, -1, prime) % prime
                    == entries[col]
                )
            col += 1
    assert col == len(heads)
    return col * len(rows)


def check_coupling(a, b, t, values, prime):
    # On pure powers the transvectant is a power of the determinant
    # times the two residual powers. Extract monomial coefficients.
    def choose(n, k):
        return comb(n, k) if 0 <= k <= n else 0

    scale = factorial(a) // factorial(a - t) * (factorial(b) // factorial(b - t))
    ans = []
    for i in range(a + 1):
        for j in range(b + 1):
            coeff = sum(
                (-1) ** k * comb(t, k) * choose(a - t, i - t + k) * choose(b - t, j - k)
                for k in range(t + 1)
            )
            den = comb(a, i) * comb(b, j)
            assert den % prime and (coeff * scale) % den == 0
            ans.append((coeff * scale // den) % prime)
    assert ans == values
    return len(values)


@cache
def exactcoefficient(a, b, t, i, j):
    def c(m, k):
        return comb(m, k) if 0 <= k <= m else 0

    z = sum(
        (-1) ** k * comb(t, k) * c(a - t, i - t + k) * c(b - t, j - k)
        for k in range(t + 1)
    )
    f = factorial(a) // factorial(a - t) * (factorial(b) // factorial(b - t))
    assert (f * z) % (comb(a, i) * comb(b, j)) == 0
    return (f * z) // (comb(a, i) * comb(b, j))


def assemble(word, fibres, prime):
    pieces = []
    for d, group in groupby(word, lambda x: x[0]):
        v = tuple(i for _, i in group)
        heads, rows = fibres[d, len(v)]
        weight, coeffs = rows[v]
        pieces.append((weight, list(zip(heads, coeffs, strict=True))))
    # All spins that can be completed to a scalar, computed from the right.
    accepts = [{0}]
    for _, options in pieces[::-1]:
        accepts.insert(
            0,
            {
                h + b - 2 * t
                for h in accepts[0]
                for b, _ in options
                for t in range(min(h, b) + 1)
            },
        )

    def paths(k, h, w, f):
        if k == len(pieces):
            assert h == w == 0
            yield f
            return
        v, opts = pieces[k]
        for b, z in opts:
            for t in range(min(h, b) + 1):
                out = h + b - 2 * t
                if out not in accepts[k + 1]:
                    continue
                scale = 0
                if f * z:
                    scale = exactcoefficient(h, b, t, (h + w) // 2, (b + v) // 2)
                yield from paths(k + 1, out, w + v, f * z * scale % prime)

    return list(paths(0, 0, 0, 1))


def read(prime, shapes):
    words, panels, hits, fibres = {}, {}, defaultdict(list), {}
    nt = nv = 0
    assembled = {}
    for line in (Path(argv[2]) / f"p{prime}.dat").read_text().splitlines():
        tag, *data = line.split()
        if tag == "C":
            r, cap, n, value = map(int, data)
            assert value == count_characters()[r, cap, n]
        elif tag == "A":
            serial, *a = map(int, data)
            assembled[serial] = a
        elif tag == "D":
            x, z, *p = map(int, data)
            panels[tuple(p)] = (x, z)
        elif tag in ("W", "B"):
            j = int(data[0])
            w = tuple(tuple(map(int, z.split(","))) for z in data[1 + (tag == "B") :])
            if tag == "W":
                words[j] = w
            else:
                hits[j].append((w, int(data[1])))
        elif tag == "H":
            d, m, *heads = map(int, data)
            rows = {}
            fibres[d, m] = (heads, rows)
        elif tag == "V":
            h, *a = map(int, data)
            rows[tuple(a[:m])] = (h, a[m:])
        elif tag == "T":
            a, b, t, *values = map(int, data)
            nt += 1
            nv += check_coupling(a, b, t, values, prime)
        else:
            raise ValueError(tag)
    assert panels == shapes
    entries = sum(check_fibre(d, m, *z, prime) for (d, m), z in fibres.items())
    print(
        "prime",
        prime,
        "profiles",
        len(panels),
        "fibres",
        len(fibres),
        "rational entries",
        entries,
        "couplings",
        nt,
        "coupling entries",
        nv,
    )
    assert set(words) == set(assembled)
    for i, w in words.items():
        assert assemble(w, fibres, prime) == assembled[i]
    print("assembled invariant entries", sum(map(len, assembled.values())))
    raw_hits(words, hits, prime == 251)


if __name__ == "__main__":
    assert __debug__
    shapes = dict(profiles(22))
    check_ranks(Path(argv[1]), shapes)
    for prime in (251, 239):
        read(prime, shapes)
