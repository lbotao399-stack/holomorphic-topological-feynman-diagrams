"""Fourth-order Wilson interval. No evaluation of the degree-thirteen line bracket.

Usage: python3 -IB interval_four.py [planar-bracket-directory]
"""

import json
import operator
import sys
from collections import Counter
from fractions import Fraction as Rational
from functools import cache, reduce
from itertools import combinations, pairwise, permutations, product
from math import factorial, lcm, prod
from pathlib import Path
from runpy import run_path

import networkx as nx
from flint import fmpq as Q
from flint import fmpq_mat as Mat
from flint import fmpz_mat as Z

BASE = (
    Path(sys.argv[1]).resolve()
    if len(sys.argv) > 1
    else Path(__file__).resolve().parent
)
ep = run_path(str(BASE / "endpoint.py"))
linear = run_path(str(BASE / "quantum.py"))["linear"]
convert, det = ep["convert"], ep["det"]
a, b, c, u, v = (ep[k] for k in "abcuv")
sp = ep["sp"]
J2 = Rational(323, 1037836800)


@cache
def two(delta):
    d = 1 + 3 * delta
    return Rational(linear(((d, 0), (0, d)), 1 + delta), factorial(d) ** 2)


@cache
def three(delta):
    d = 2 + 3 * delta
    out = {}
    for i in range(d + 1):
        for j in range(d - i + 1):
            k = d - i - j
            w = ((i + k, 0), (0, i + j), (j, k))
            value = Rational(
                (-1) ** (j + k) * linear(w, 2 + delta),
                prod(factorial(x) for t in w for x in t),
            )
            if value:
                out[i, j, k] = value
    return out


def value(probes, delta):
    x, y, z = probes
    A, B, C = [convert(det(a, b)) for a, b in ((x, y), (y, z), (z, x))]
    ns = [m.denominator for m in three(delta).values()]
    denominator = lcm(*ns)
    return sum(
        A**i * B**j * C**k * int(m * denominator)
        for (i, j, k), m in three(delta).items()
    ), denominator


def calc(shape, perm):
    triple = sum(shape) == 5
    ori, F, probes = ep["integrand"](triple, shape, perm)
    probes = probes[::-1]
    factors = [convert(f) for f in F]
    if triple:
        pref = convert(-u * v)
        m = perm.index(1)
        base, d0 = value(probes, 0)
        correction, d2 = value(probes, 2)
    else:
        pref = convert(sp.cancel(ori / (a * b * c**2 * (a + b + c))))
        m = -1
        D = convert(det(*probes))
        base, d0 = D, 2
        correction, d2 = D**7 * two(2).numerator, two(2).denominator
    common = prod(factors) * pref
    test = ep["integ"](common * base, shape, m) / d0
    assert test == ep["calc"](shape, perm, 0)[0]
    bulk = J2 * ep["integ"](common * base * sum(f**6 for f in factors), shape, m) / d0
    swap = ep["integ"](common * correction, shape, m) / d2
    return bulk, swap


def lower():
    assert (
        two(0) == Rational(1, 2)
        and two(1) == 0
        and two(2) == Rational(7, 4 * factorial(7) ** 2)
    )
    for delta in range(3):
        poly = three(delta)
        print(
            "delta",
            delta,
            "pair",
            two(delta),
            "triple monomials",
            len(poly),
            flush=True,
        )
        d = 2 + 3 * delta
        for i in range(d + 1):
            for j in range(d - i + 1):
                k = d - i - j
                assert poly.get((i, j, k), 0) == poly.get((j, i, k), 0)
                if not delta % 2:
                    assert (
                        poly.get((i, j, k), 0)
                        + poly.get((j, k, i), 0)
                        + poly.get((k, i, j), 0)
                        == 0
                    )
    total = []
    for shape, size in (((1, 3, 2), 2), ((2, 2, 2), 1), ((2, 2, 1), 6)):
        row = []
        for perm in permutations(range(3 if size == 6 else 2)):
            if len(row) == size:
                break
            x = calc(shape, perm)
            row.append(x)
            print(shape, perm, *x, flush=True)
        net = [sum(v) for v in zip(*row)]
        print("net", shape, *net, sum(net), flush=True)
        total.append([(-1 if size == 6 else 1) * t for t in net])
    net = [sum(v) for v in zip(*total)]
    print("conversion", *net, sum(net), "s^6 V^2", sum(net) * 1536**2, flush=True)

    assert sum(net) == Rational(40993968564427, 128095450340338115002368000000)
    A, B, C = sp.symbols("A B C")

    def jump(A, B, C):
        return sum(A**i * B**j * C**k * m for (i, j, k), m in three(1).items())

    assert (
        sp.expand(
            (jump(A, B, C) - jump(-A, -C, -B)) * 4320
            - A**3 * (A * B + A * C + 6 * B**2 - 14 * B * C + 6 * C**2)
        )
        == 0
    )


@cache
def indices(n, d):
    if n == 1:
        return [(d,)]
    return [(i,) + x for i in range(d + 1) for x in indices(n - 1, d - i)]


@cache
def terms(n, delta):
    d = n - 1 + 3 * delta
    out = {}
    for x, y in product(indices(n, d), repeat=2):
        w = tuple(zip(x, y))
        if (0, 0) in w:
            continue
        c = linear(w, n - 1 + delta)
        if c:
            out[w] = Rational(c, prod(factorial(i) for i in x + y))
    for w, c in out.items():
        assert out[w[::-1]] == (-1) ** (n - 1 + delta) * c
    den = lcm(*(v.denominator for v in out.values()))
    return [(w, int(c * den)) for w, c in out.items()], den


def word_coefficients():
    for L, delta in ((3, 1), (4, 1), (2, 0), (3, 0), (4, 0), (5, 0)):
        poly, den = terms(L, delta)
        for w, c in poly:
            assert sum(x for x, y in w) == sum(y for x, y in w) == L - 1 + 3 * delta
        print("word length, extra order, terms, denominator", L, delta, len(poly), den)
    # No term of word degree exceeding eight in either coordinate is requested.


def candidates(degrees):
    n = len(degrees)

    def visit(i, d, edges):
        if i == n:
            if len(set(places(n, edges))) == 1:
                yield edges
            return
        for local in combinations((j for j in range(i + 1, n) if d[j]), d[i]):
            if any((j, k) in edges for j, k in combinations(local, 2)):
                continue
            if any(
                (a, i) in edges and any((a, j) in edges for j in local)
                for a in range(i)
            ):
                continue
            e = tuple((i, j) for j in local)
            yield from visit(
                i + 1, tuple(y - int(k in local) for k, y in enumerate(d)), edges + e
            )

    yield from visit(0, degrees, ())


def places(n, edges):
    labels = list(range(n))
    for i, j in edges:
        x, y = labels[i], labels[j]
        if x != y:
            labels = [x if t == y else t for t in labels]
    return labels


def graphset(h, L):
    """Unlabelled bulk vertices, labelled p and q, arbitrary time labels summed later."""
    n = 2 * h + 2 - L
    for i, j in product(range(2), repeat=2):
        count = L - i - j
        if count + 2 > n:
            continue
        probes = tuple([0] * i + [1] * j + list(range(2, 2 + count)))
        degrees = tuple(3 - int(v in probes) - int(v < 2) for v in range(n))
        labels = [
            (0, 1) + a + b
            for a, b in product(
                permutations(range(2, 2 + count)), permutations(range(2 + count, n))
            )
        ]
        seen = set()
        for edges in candidates(degrees):
            if edges in seen:
                continue
            orbit = {
                tuple(sorted(tuple(sorted((labels[k], labels[t]))) for k, t in edges))
                for labels in labels
            }
            seen.update(orbit)
            assert len(labels) % len(orbit) == 0
            yield edges, probes, len(labels) // len(orbit)


def sign(seq):
    return (-1) ** sum(i > j for i, j in combinations(seq, 2))


def take(A, rs, cs):
    return Mat([[A[i, j] for j in cs] for i in rs])


def diag(t):
    A = Mat(len(t), len(t))
    for i, x in enumerate(t):
        A[i, i] = x
    return A


def area(x, y):
    return x[0] * y[1] - x[1] * y[0]


@cache
def frame(edges, probes):
    """Signed chord completion of the grounded incidence matrix."""
    n = max(max(e) for e in edges) + 1
    L = len(probes)
    e = len(edges)
    E = e + L
    h = E - n
    ell = h - L + 1
    D = Mat(E, n)
    flags = [[] for _ in range(n)]
    for k, (i, j) in enumerate(edges + tuple((x, n) for x in probes)):
        D[k, i] = 1
        flags[i].append(2 * k)
        if j < n:
            D[k, j] = -1
            flags[j].append(2 * k + 1)
    for i in (0, 1):
        flags[i].append(2 * E + i)
    assert all(len(f) == 3 for f in flags)
    tree = []
    for k, (i, j) in enumerate(edges):
        loc = places(n, [edges[t] for t in tree])
        if loc[i] != loc[j]:
            tree.append(k)
    tree.append(E - 1)
    chords = [i for i in range(E) if i not in tree]
    U = Mat(E, h)
    for idx, k in enumerate(chords):
        U[k, idx] = 1 if k < e else -1
    aug = Mat([D.tolist()[i] + U.tolist()[i] for i in range(E)])
    s = aug.det()
    assert s in [1, -1]
    C = take(aug.inv(), range(n, E), range(E))
    assert C * D == Mat(h, n)
    for i in range(L):
        assert all(
            -C[j, e + i] == int(j == ell + i) - int(j >= ell and i == L - 1)
            for j in range(h)
        )
    heads = [2 * (e + i) + 1 for i in range(L)]
    sigma = sign(heads + reduce(operator.iadd, flags, [])) * s
    sigma *= (-1) ** (
        n * (n + 1) // 2 + n * E + h * (h - 1) // 2 + ell + 1 + L * (L - 1) // 2 + L - 2
    )
    return D, C, flags, sigma


def geom(edges, probes, t):
    D, C, flags, sigma = frame(edges, probes)
    h = C.nrows()
    E = C.ncols()
    L = len(probes)
    ell = h - L + 1
    A = diag([1 / Q(x) for x in t]) * D
    Y = take(A * (D.transpose() * A).inv(), range(E), range(2))
    p, q = [(1, 0), (0, 1)]
    mom = [(v[0] * s, v[1] * s) for v in Y.tolist() for s in (-1, 1)] + [p, q]
    factors = [area(mom[i], mom[j]) for i, j, k in flags]
    K = (C * diag([v[0] for v in Y.tolist()])).tolist() + (
        C * diag([v[1] for v in Y.tolist()])
    ).tolist()
    M = C * diag(t) * C.transpose()
    C0 = take(C, range(ell), range(E)) if ell else Mat(0, E)
    S = take(M, range(ell), range(ell)) if ell else Mat(0, 0)
    B = Mat(h, L - 1)
    for j in range(L - 1):
        B[j + ell, j] = 1
    V = C.transpose() * M.inv() * B
    g = (B.transpose() * M.inv() * B).inv()
    cov = -C.transpose() * M.inv() * C / 2
    return sigma, prod(factors), C0, K, V, g, cov, S.det(), M.det(), Y


@cache
def edge(left, right):
    if set(left) & set(right) or len(left) + len(right) != 2:
        return None
    (idx,) = {0, 1, 2} - set(left + right)
    return idx, (-1) ** (idx + len(right)) * sign(left + right)


@cache
def compatible(known):
    masks = [m for m in known if m is not None]
    seen = sum(masks, ())
    if len(set(seen)) != len(seen):
        return ()
    rem = tuple(i for i in range(3) if i not in seen)
    if None not in known:
        return (known,) if not rem else ()
    j = known.index(None)
    return sum(
        (
            compatible(known[:j] + (m,) + known[j + 1 :])
            for d in range(min(len(rem), 2) + 1)
            for m in combinations(rem, d)
        ),
        (),
    )


@cache
def vertex_options(face, known, opposite):
    valid = []
    for m in compatible(known):
        slots = []
        for k, slot, prev in zip(face, m, opposite):
            if prev is None:
                continue
            value = edge(prev, slot) if k % 2 else edge(slot, prev)
            if not value:
                break
            j, sgn = value
            slots.append((k // 2, j, sgn))
        else:
            valid.append((m, slots))
    return valid


def component(edges, probes, order, vec):
    """Independent summation over component masks before the real Wick pairs."""
    _, _, flags, _ = frame(edges, probes)
    E = len(edges) + len(probes)
    n = len(flags)
    heads = [2 * (len(edges) + i) + 1 for i in order]
    fixed = {
        2 * E: (),
        2 * E + 1: (),
        **{i: () if i in (heads[0], heads[-1]) else (0,) for i in heads},
    }
    out = Q(0)

    def visit(rest, mask, coeff):
        nonlocal out
        if not rest:
            odd = [heads[-1], heads[0]]
            for face in flags:
                loc = []
                for k in face:
                    if len(mask[k]) != 1:
                        odd.append(k)
                        loc.append(-1)
                    loc += mask[k]
                coeff *= sign(loc)
            out += coeff * sign(odd)
            return
        i = min(
            rest,
            key=lambda i: prod(
                1 if k >= 2 * E or k ^ 1 in mask else 8 for k in flags[i]
            ),
        )
        face = flags[i]
        known = tuple(mask.get(k) for k in face)
        opposite = tuple(mask.get(k ^ 1) if k < 2 * E else None for k in face)
        for m, slots in vertex_options(tuple(face), known, opposite):
            net = coeff
            for k, j, sgn in slots:
                net *= sgn * vec[k][j]
                if not net:
                    break
            else:
                visit(rest - {i}, {**mask, **dict(zip(face, m))}, net)

    visit(set(range(n)), fixed, Q(1))
    return out


def point(edges, probes, t, order):
    sigma, _F, C0, K, V, _g, _cov, _S, _M, Y = geom(edges, probes, t)
    L = len(probes)
    tau = [Q(order.index(i), L - 1) for i in range(L)]
    T = V * Mat([[u - tau[-1]] for u in tau[:-1]]) / 2
    vectors = [[T[i, 0], *k] for i, k in enumerate(Y.tolist())]
    orig = component(edges, probes, order, vectors)
    reduced = [[x * T[i, 0] for i, x in enumerate(row)] for row in C0.tolist()] + K
    value = (
        Mat([row[1:] for row in reduced]).det()
        * sigma
        / (2 * t[0])
        * (-1) ** (len(K) // 2 + L - 2)
    )
    assert value == orig, (value, orig, edges, probes, order)
    return value


def integer(x):
    assert x.denominator == 1
    return int(x.numerator)


def pair(edges, probes, t):
    """Integral numerators D and P before pole cancellation."""
    _sigma, _F, C0, K, V, _g, cov, S, U, _Y = geom(edges, probes, t)
    E = len(t)
    d = 3
    assert C0.nrows() == d and len(probes) == 2
    K = Z([[integer(x * U) for x in row] for row in K])
    C0 = Z([[integer(x) for x in row] for row in C0.tolist()])
    S, U = integer(S), integer(U)
    v = [integer(V[i, 0] * U) for i in range(E)]
    k = [[integer(-2 * cov[i, j] * U) for j in range(E)] for i in range(E)]
    D = P = 0
    for labels in combinations(range(1, E), d):
        rest = tuple(i for i in range(1, E) if i not in labels)
        val = sign(labels + rest) * int(
            Z([[C0[i, j] for j in labels] for i in range(d)]).det()
        )
        if not val:
            continue
        weight = val * int(Z([[K[i, j] for j in rest] for i in range(K.nrows())]).det())
        i, j, h = labels
        D += weight * v[i] * v[j] * v[h]
        P += weight * (v[i] * k[j][h] + v[j] * k[i][h] + v[h] * k[i][j])
    return D, P, U, S


def profile(edges, probes):
    """Every nonempty proper sector. The short internal square gets a half gain."""
    E = len(edges) + len(probes)
    n = max(max(e) for e in edges) + 1
    whole = edges + tuple((p, n) for p in probes)
    bad = False
    minval = 1000
    border = 0
    for ind in range(1, (1 << E) - 1):
        chosen = [e for i, e in enumerate(whole) if ind >> i & 1]
        inside = [e for e in chosen if e[1] != n]
        other = [e for i, e in enumerate(whole) if not ind >> i & 1]
        outside = [e for e in other if e[1] != n]
        s = len(chosen)
        h = s - n - 1 + len(set(places(n + 1, chosen)))
        ell = len(inside) - n + len(set(places(n, inside)))
        rs = len(inside) + 1 - len(set(places(n, outside)))
        rc = s + 1 - len(set(places(n + 1, other)))
        if s > 2 * rc + rs:
            bad = True
        val = 2 * s - 4 * h - ell - rs
        if val == 0 and s == 4 and h == ell == 1 and rs == 3:
            border += 1
            val += 1
        minval = min(minval, val)
    return bad, minval, border


def stencil(C0, K):
    ell = C0.nrows()
    E = C0.ncols()
    for J in combinations(range(1, E), ell):
        H = tuple(i for i in range(1, E) if i not in J)
        d = take(C0, range(ell), J).det() if ell else Q(1)
        if not d:
            continue
        val = d * sign(J + H) * take(Mat(K), range(len(K)), H).det()
        if val:
            yield J, val


def pair_test(edges, probes, t, targets):
    D, P, U, S = pair(edges, probes, t)
    assert D % (t[0] * U**7) == P % (t[0] * U**6) == 0
    assert D or P
    _sigma, _F, C0, K, V, g, cov, S0, U0, _Y = geom(edges, probes, t)
    assert U == U0 and S == S0 and g[0, 0] * S == U
    # Absolute one-dimensional moments after dividing out sqrt(g/pi).
    d = q = Q(0)
    for (i, j, h), weight in stencil(C0, K):
        d += weight * V[i, 0] * V[j, 0] * V[h, 0] * g[0, 0]
        q += weight * (V[i, 0] * cov[j, h] + V[j, 0] * cov[i, h] + V[h, 0] * cov[i, j])
    assert (d + q) * 2 * S * U**10 == 2 * D - S * P
    found = nx.Graph(list(edges) + [(probes[0], 8), (8, 9), (9, probes[1])])
    match = [k for k, T in enumerate(targets) if nx.is_isomorphic(found, T)]
    assert len(match) == 1
    return match[0]


def census():
    table = BASE.parents[4] / "deepen/o3/higher_orders/four-loop-graphs.json"
    shapes = json.loads(table.read_text())
    targets = [
        nx.Graph([e for row in G["chains"] for e in pairwise(row)]) for G in shapes
    ]
    mapped = Counter()
    allpoints = 0
    print(
        "folded cycles, probes, graphs, rank survivors, critical squares, ordered checks"
    )
    for h in range(1, 5):
        for L in range(2, h + 2):
            count = live = squares = tests = 0
            for edges, probes, aut in graphset(h, L):
                count += 1
                bad, exponent, border = profile(edges, probes)
                E = len(edges) + L
                t = [(j + 5) ** 3 + 3 * j for j in range(E)]
                nonzero = False
                for order in permutations(range(L)):
                    val = point(edges, probes, t, order)
                    tests += 1
                    nonzero |= bool(val)
                assert nonzero != bad
                if not bad:
                    assert exponent > 0
                    live += 1
                    squares += border
                    if (h, L) == (4, 2):
                        mapped[pair_test(edges, probes, t, targets)] += 1
            print(h, L, count, live, squares, tests, flush=True)
            allpoints += tests
    assert allpoints == 962
    print("ordered point checks", allpoints)
    print(
        "two probes at order four, bulk graph and multiplicity", sorted(mapped.items())
    )
    assert len(mapped) == 29 and sum(mapped.values()) == 44


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    lower()
    word_coefficients()
    census()
