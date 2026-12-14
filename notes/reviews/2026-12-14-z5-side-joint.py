"""Exact shared-charge graph tests via determinant expansion, resultants and power signs."""

from itertools import combinations
from functools import lru_cache
from flint import (
    nmod_poly as P,
    nmod_mat as N,
    fmpq as Q,
    fmpz as Z,
    fmpq_mat as M,
    fmpz_mat as D,
    fmpz_poly as F,
    fmpz_mpoly_ctx,
)
from pathlib import Path
from hashlib import sha256
from math import lcm, prod
from collections import Counter
import json, sys

HOME = Path(__file__).resolve().parent
root = HOME.parents[1] / "explore/circuit-general"


def proof(t):
    return json.loads((HOME / f"2026-12-13-z5-side-{t}.json").read_bytes())


def tensor(i):
    if i in (83, 94):
        f = json.loads((root / f"bulk3-star/graph_{i:03d}.json").read_bytes())[
            "first_current_coefficients"
        ]
    else:
        f = json.loads((root / f"bulk3-angular/current_{i}.json").read_bytes())[
            "currents"
        ]
    return [
        M([[Q(str(c.get(k, 0))) for k in ("1", "z3", "z5", "z3*z3", "z7")] for c in e])
        for e in f
    ]


algebra = fmpz_mpoly_ctx.get(("a", "b", "c"))


def primitive(l):
    g = Z(0)
    for x in l:
        g = g.gcd(x)
    return [int(x // g) for x in l]


def integral(T):
    d = lcm(*(int(x.q) for x in T.entries()))
    a = primitive([int(z * d) for z in T.entries()])
    return [
        algebra.from_dict({(1, 0, 0): a[j], (0, 1, 0): a[j + 5], (0, 0, 1): a[j + 10]})
        for j in range(5)
    ]


def det(rows):
    # Laplace expansion, retaining the occupied columns.
    v = {0: 1}
    for row in rows:
        w = {}
        for mask, x in v.items():
            for j, t in enumerate(row):
                if (mask >> j) & 1:
                    continue
                b = mask | (1 << j)
                a = x * t
                w[b] = w.get(b, 0) + (-a if (mask >> j).bit_count() & 1 else a)
        v = w
    return v[31]


powers = [(i, j, 5 - i - j) for i in range(6) for j in range(6 - i)]


def coeff(rows):
    d = det(rows).to_dict()
    return primitive([d.get(t, 0) for t in powers])


def matrices(adjust=True):
    doc = proof("five")
    for i, j in (((22, 1), (26, 1), (108, 1), (114, 2)) if adjust else ()):
        doc["samples"][i][2][j][5] += 512
    indices = doc["graphs"]
    labels = doc["labels"]
    B = {i: tensor(i) for i in indices}
    for idx, (exps, ops, mixtures) in zip(
        combinations(indices, 5), doc["samples"], strict=True
    ):
        T = M(
            [[int(j == k) * (Q(2) ** h) for k, h in enumerate(exps)] for j in range(5)]
        )
        for i, j, k in ops:
            for h in range(5):
                T[h, i] += k * T[h, j] / 2
        assert T.det()
        assert all(len(cs) == 8 and max(map(abs, cs)) <= 4060 for cs in mixtures)
        rows = [
            integral(sum((w * B[i][l] for w, l in zip(cs, labels)), M(3, 5)) * T)
            for cs, i in zip(mixtures, idx)
        ]
        yield idx, coeff(rows)


def sections(F, p):
    # Quintics f(u,v,1) at u=0,..,25
    A = [[0] * (6 - j) for j in range(6)]
    for w, (i, j, k) in zip(F, powers):
        A[j][i] = w % p
    if not A[-1][0]:
        return None
    u = [P(a, p) for a in A]
    return [P([int(t(x)) for t in u], p) for x in range(26)]


def interpolation(p):
    return N([[pow(i, j, p) for j in range(26)] for i in range(26)], p).inv()


def eliminant(A, B, V, p):
    f = V * N([[a.resultant(b)] for a, b in zip(A, B)], p)
    return P(f.entries(), p)


def certify(curves):
    # Subset-sum candidates 0..12, a prime larger than 5 and a transposition.
    pairs = list(combinations(range(len(curves)), 2))
    tests = {a: [] for a in pairs}
    left = {a: (8191, False, False) for a in pairs}
    for p in range(29, 5000, 2):
        if not Z(p).is_prime():
            continue
        A = [sections(F, p) for F in curves]
        V = interpolation(p)
        for a in list(left.keys()):
            i, j = a
            if not A[i] or not A[j]:
                continue
            g = eliminant(A[i], A[j], V, p)
            if g.degree() != 25 or g.gcd(g.derivative()).degree() != 0:
                continue
            c = sorted(f.degree() for f, m in g.factor()[1])
            s = 1
            for k in c:
                s |= s << k
            s0, h, t = left[a]
            u = (
                s0 & s,
                h or any(x % 7 == 0 or x in (11, 13, 17, 19, 22, 23) for x in c),
                t or [x for x in c if x % 2 == 0] == [2],
            )
            if u != left[a]:
                tests[a].append([p, c])
                left[a] = u
            if u == (1, True, True):
                del left[a]

        if not left:
            return list(tests.values())
    raise AssertionError(left)


@lru_cache(None)
def interp(n):
    return D([[i**j for j in range(n + 1)] for i in range(n + 1)]).inv()


def spectrum(A):
    # For b=1, use a=0..15, c variable.
    vals = []
    for i in range(16):
        power = [1, i, i * i, i**3, i**4, i**5]
        vals.append(
            [
                D(
                    [
                        [
                            sum(
                                row[powers.index((l, 5 - l - k, k))] * power[l]
                                for l in range(6 - k)
                            )
                            for k in range(6)
                        ]
                        for row in A
                    ]
                ).det()
            ]
        )
    p = interp(15) * D(vals)
    f = primitive([int(a) for a in p.entries()])
    if f[-1] < 0:
        f = [-z for z in f]
    return f


def params(v):
    q = [F([z for z, (i, j, k) in zip(v, powers) if j == d]) for d in range(6)]
    return [F([g(t) for g in q]) for t in range(26)]


def getf(a, b):
    # Res_y(A(x,y,1),B(x,y,1)), normalized by integer content.
    vals = [f.resultant(g) for f, g in zip(a, b)]
    w = interp(25) * D([[v] for v in vals])
    f = F(primitive([int(x) for x in w.entries()]))
    assert f.degree() == 25
    return f


def all_pencils():
    doc = proof("fields")
    indices = doc["graphs"]
    B = {i: tensor(i) for i in indices}
    for j in range(16):
        A = {i: integral(B[i][j]) for i in indices}
        rows = {S: coeff([A[i] for i in S]) for S in combinations(indices, 5)}
        for S in combinations(indices, 6):
            yield j, S, [rows[T] for T in combinations(S, 5)]


def all_operations():
    curves = list(matrices())
    for S, a in curves:
        yield F([z for z, t in zip(a, powers) if t[2] == 0])
    for j, S, M0 in all_pencils():
        yield F(spectrum(M0))
    curves = [params(f) for _, f in curves]
    for a, b in combinations(curves, 2):
        yield getf(a, b)


def tree(v):
    if len(v) <= 16:
        return prod(v), v, None
    a = tree(v[: len(v) // 2])
    b = tree(v[len(v) // 2 :])
    return a[0] * b[0], a, b


def mark(v, layout):
    # Return two bit strings, Legendre negatives and zero tests.
    x = bytearray()

    def rec(T, y):
        if T[2] is None:
            x.extend(48 + (1 - y.jacobi(Q)) for Q in T[1])
        else:
            a, b = T[1:]
            rec(a, y % a[0])
            rec(b, y % b[0])

    rec(layout, v)
    return int(x.replace(b"1", b"0").replace(b"2", b"1"), 2), int(
        x.replace(b"2", b"0"), 2
    )


def count(g):
    # Split the positive ray at 1. The two reparametrizations halve the interval x/(1+x).
    assert g(0)
    S = F([1, 2])

    def pos(f):
        a = [u > 0 for u in f if u]
        V = sum(b != c for b, c in zip(a, a[1:]))
        if V < 2:
            return V
        assert f(1)
        q = F(f.coeffs()[::-1])(S)
        return pos(f(S)) + pos(F(q.coeffs()[::-1]))

    return pos(g) + pos(g(F([0, -1])))


def primes(n):
    out = []
    for i in range(1000000001, 1001000000, 2):
        if Z(i).is_prime():
            out.append(Z(i))
        if len(out) == n:
            return out
    raise ArithmeticError


def combined():
    p = primes(9500)
    B = tree(p)
    signs = []
    zero = 0

    real = Counter()
    digest = sha256()
    for i, f in enumerate(all_operations()):
        D = f.discriminant()
        x, y = mark(D, B)
        a = count(f)
        assert a > 0 and a % 2 and D and int(D < 0) == ((f.degree() - a) // 2) % 2
        digest.update(f"{i} {a} {x:x} {y:x}\n".encode())
        signs.append(x)
        zero |= y
        real[f.degree(), a] += 1

    piv = {}
    for x in signs:
        x &= ~zero
        while x and (h := x.bit_length()) in piv:
            x ^= piv[h]
        if x:
            piv[x.bit_length()] = x

    assert len(piv) == len(signs) == 9345
    return dict(
        rank=len(piv),
        zeros=zero.bit_count(),
        digest=digest.hexdigest(),
        real=sorted([k, n, c] for (k, n), c in real.items()),
    )


large = 2**61 - 1


def separated_pairs(curves):
    A = [sections(f, large) for f in curves]
    V = interpolation(large)
    polys = []
    for a, b in combinations(A, 2):
        w = eliminant(a, b, V, large)
        assert w.degree() == 25
        polys.append(w)
    return clean(polys)


def clean(polys):
    while len(polys) > 1:
        polys = [a * b for a, b in zip(polys[::2], polys[1::2])] + (
            [polys[-1]] if len(polys) % 2 else []
        )
    z = polys[0]
    assert z.gcd(z.derivative()).degree() == 0
    return z.degree()


def norm(coefficients):
    # Recover a single linear factor in the quintic residue field,
    # then test its identity on six points.
    x = P([0, 1], 2)
    f = P([a % 2 for a, (i, j, k) in zip(coefficients, powers) if k == 0], 2)
    assert f.degree() == 5 and [y.degree() for y, e in f.factor()[1]] == [5]
    b = P([a % 2 for a, (i, j, k) in zip(coefficients, powers) if k == 1], 2)
    r = -(b * pow(f.derivative(), 30, f)) % f
    assert r.degree() >= 2
    # evaluate the line at six distinct field points
    for i in range(6):
        Y = P([(i >> j) & 1 for j in range(3)], 2)
        X = (x * Y + r) % f
        assert (
            not sum(X**a * Y**b for c, (a, b, k) in zip(coefficients, powers) if c % 2)
            % f
        )
    return tuple(a % 2 for a in coefficients)


def smooth(C):
    E = [(i, j, 10 - i - j) for i in range(11) for j in range(11 - i)]
    basis = {q: k for k, q in enumerate(E)}
    rows = []
    for s in range(3):
        for i in range(7):
            for j in range(7 - i):
                r = [0] * 66
                for key, c in zip(powers, C):
                    if key[s]:
                        q = tuple(
                            t + w - int(l == s)
                            for l, (t, w) in enumerate(zip(key, (i, j, 6 - i - j)))
                        )
                        r[basis[q]] = c * key[s] % large
                rows.append(r)
    return N(rows, large).rank() == 66


def charfive(C):
    F0 = [a for a, (i, j, k) in zip(C, powers) if k == 0]
    for p in range(11, 3000, 2):
        if not Z(p).is_prime() or F0[-1] % p == 0:
            continue
        g = P([a % p for a in F0], p)
        w = [f.degree() for f, m in g.factor()[1]]
        if sum(w) == 5 and sorted(w) in ([1, 1, 1, 2], [2, 3]):
            return p
    raise ArithmeticError()


def all_five():
    doc = proof("five")
    assert doc["labels"] == [0, 1, 3, 5, 7, 13, 14, 15]
    old = list(matrices(False))
    new = list(matrices())
    for oldrow, newrow in zip(old, new):
        assert oldrow[0] == newrow[0] and norm(oldrow[1]) == norm(newrow[1])
    assert len(set(map(lambda z: norm(z[1]), new))) == 88
    entries = []
    for records in (old, new):
        h = sha256()
        seven = []
        for ids, C in records:
            assert smooth(C)
            h.update((json.dumps([ids, C]) + "\n").encode())
            seven.append(charfive(C))
        entries.append([h.hexdigest(), max(seven)])
    assert entries[0][0] == doc["results"]["polynomials"]
    return entries, [c for _, c in new]


def check15(F0, proofdata):
    s = 255
    big = swap = False
    for p, types in proofdata:
        assert Z(p).is_prime() and F0[-1] % p
        w = [f.degree() for f, e in P([a % p for a in F0], p).factor()[1]]
        assert sum(w) == 15 and sorted(w) == types
        m = 1
        for l in w:
            m |= m << l
        s &= m
        big |= any(l in (11, 13) for l in w)
        swap |= [l for l in w if l % 2 == 0] == [2]
    assert s == 1 and big and swap


def test_six(curves):
    # The leading degree-five matrix gives an immediate membership test.
    # Evaluate all 126 quintics in all 1344 quotient spaces.
    doc = proof("fields")
    h = sha256()
    B = N([[x % large for x in c] for c in curves], large)
    out = []
    for (j, S, R), (n, cases) in zip(
        all_pencils(), (v for t in doc["by_label"] for v in t), strict=True
    ):
        f = spectrum(R)
        check15(f, cases)
        h.update(json.dumps([j, S, f]).encode() + b"\n")
        out.append(P([z % large for z in f], large))
        assert out[-1].degree() == 15
        lead = N(
            [[x % large for x, t in zip(c, powers) if t[1] == 0] for c in R], large
        )
        assert lead.det()
        A = N([[x % large for x in c] for c in R], large)
        L = lead.inv() * A
        H = N(
            [
                [B[i, k] for k, t in enumerate(powers) if t[1] == 0]
                for i in range(B.nrows())
            ],
            large,
        )
        diff = B - H * L
        assert all(any(diff[i, k] for k in range(21)) for i in range(B.nrows()))
    assert h.hexdigest() == doc["polynomials"]
    return [h.hexdigest(), clean(out)]


def short():
    assert Z(large).is_prime()
    docs, curves = all_five()
    pairs = separated_pairs(curves)
    six = test_six(curves)
    tags = certify(curves)
    return dict(
        five=docs,
        common_powers=88,
        pair_degree=pairs,
        six=six,
        pairs=len(tags),
        limit=max(p for v in tags for p, f in v),
        frobenius=sha256(json.dumps(tags, separators=(",", ":")).encode()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(combined() if "--long" in sys.argv else short(), indent=1))
