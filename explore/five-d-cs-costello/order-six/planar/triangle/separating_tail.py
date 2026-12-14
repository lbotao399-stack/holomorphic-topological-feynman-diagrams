"""Relative-scale decomposition of the signed five-vertex active tail."""

from collections import Counter
from functools import cache
from itertools import permutations
from hashlib import sha256
from tri import orientation
from math import comb, factorial
from itertools import combinations
from flint import fmpq as Q, fmpq_mat as M
from tri import key, tri, diags, chord, sign
from tail_pfaffian import finite, classify
from split_tail import coordinates
from support import separator_sets
from math import prod
import json


def shells(T):
    edges = diags(T)
    slices = [((0, 1, 2), set(range(3, 8)))] + sorted(
        separator_sets(T), key=lambda p: -len(p[1])
    )
    labels = [
        tuple(sorted(I - (slices[j + 1][1] if j + 1 < len(slices) else set())))
        for j, (S, I) in enumerate(slices)
    ]
    end = next(j for j, L in enumerate(labels) if 3 in L)
    corner = end + 1 < len(labels)
    assert end + 1 + corner == len(labels)
    return labels, [S for S, I in slices], end, corner


def lap(E, W, J):
    return M(
        [
            [
                sum(W[e] for e in E if i in e) if i == j else -W.get(chord((i, j)), 0)
                for j in J
            ]
            for i in J
        ]
    )


def split(T, Y, W):
    # Local positive blocks from innermost to outermost.
    sets, bounds, term, corner = shells(T)
    amounts = W.copy()
    contributions = []
    for j in reversed(range(len(sets))):
        I = sets[j]
        S = bounds[j]
        n = len(I)
        E = [e for e in W if set(e).intersection(I) and set(e) <= set(I + S)]
        assert len(E) == 3 * n
        row = {e: amounts[e] for e in E}
        L = lap(E, row, I)
        harmonic = L.solve(M([[row.get(chord((i, k)), 0) for k in S] for i in I]))
        assert harmonic * M([Y[k] for k in S]) == M([Y[i] for i in I])
        # Construct the shape frame and cancel the infinitesimal Schur conductances.
        eq = M(
            [
                [Y[x + y - i][u] - Y[i][u] if i in (x, y) else 0 for x, y in E]
                for i in I
                for u in (0, 1)
            ]
        )
        R, rk = eq.rref()
        assert rk == 2 * n
        pivots = [next(v for v in range(3 * n) if R[k, v]) for k in range(rk)]
        free = [v for v in range(3 * n) if v not in pivots]
        local = [row] + [
            {
                e: -R[pivots.index(v), axis] if v in pivots else Q(int(v == axis))
                for v, e in enumerate(E)
            }
            for axis in free[:-1]
        ]
        assert M([[r[e] for r in local] for e in E]).rank() == n
        basis = []
        for r in local:
            assert eq * M([[r[e]] for e in E]) == M(2 * n, 1)
            v = {e: r.get(e, Q()) for e in W}
            A = M([[r.get(chord((k, i)), 0) for i in I] for k in S]) * harmonic
            assert A == A.transpose()
            for u, b in combinations(range(3), 2):
                e = chord((S[u], S[b]))
                if e in W:
                    v[e] = -A[u, b]
                    if r is row:
                        assert A[u, b] > 0
                        amounts[e] += A[u, b]
            basis.append(v)
        contributions.append(basis)
    contributions.reverse()
    assert all(sum(c[0][e] for c in contributions) == W[e] for e in W)
    d = {e: tuple(c[0][e] for c in contributions) for e in W}
    return term, corner, contributions, d


def test_data(T, Y, shells, term, lambdas):
    inds = list(range(len(shells)))
    vectors = [
        (j, w)
        for j, r in enumerate(shells)
        for k, w in enumerate(r)
        if k != 0 or j != term
    ]
    E = diags(T)
    W = {e: sum(lambdas[j] * shells[j][0][e] for j in inds) for e in E}
    dW = {e: [w[e] * lambdas[j] for j, w in vectors] for e in E}
    assert min(W.values()) > 0
    edge = [e for e in E if 3 in e]
    area = Q()
    da = [Q() for v in vectors]
    nxt = {f[(f.index(3) + 1) % 3]: f[(f.index(3) + 2) % 3] for f in T if 3 in f}
    ring = [min(nxt)]
    while nxt[ring[-1]] != ring[0]:
        ring.append(nxt[ring[-1]])
    for i, j in combinations(ring, 2):
        e, g = chord((i, 3)), chord((j, 3))
        val = (Y[i][0] - Y[3][0]) * (Y[j][1] - Y[3][1]) - (Y[i][1] - Y[3][1]) * (
            Y[j][0] - Y[3][0]
        )
        area += W[e] * W[g] * val
        for v in range(4):
            da[v] += (W[e] * dW[g][v] + dW[e][v] * W[g]) * val
    X = sum(W[e] for e in edge)
    dX = [sum(dW[e][v] for e in edge) for v in range(4)]
    w = {e: W[e] / X for e in E}
    dw = {e: [(dW[e][v] - w[e] * dX[v]) / X for v in range(4)] for e in E}
    m = [sum(w[e] for e in E if j in e) for j in range(4, 8)]
    dm = [[sum(dw[e][v] for e in E if j in e) for v in range(4)] for j in range(4, 8)]
    (base, extra), rad = finite(
        (
            range(4),
            w,
            dw,
            m,
            dm,
            area / X**2,
            [(da[v] - 2 * area * dX[v] / X) / X**2 for v in range(4)],
        ),
        Q(1),
    )
    L = lap(E, W, range(3, 8))
    diff = [lap(E, {e: row[v] for e, row in dW.items()}, range(3, 8)) for v in range(4)]
    # sqrt of normalized minor costs two powers of X in the final answer
    rational = (6 * area * base / X**2 + extra) * X**2
    assert rational
    return L, diff, [j for j, v in vectors], area, da, rational


def expand(L, d, blocks, area, da, corner):
    """The one-curvature and zero-curvature coefficients at unit shell scales."""
    R = range(4)
    G = L.inv()
    A = [u * G for u in d]
    z = [[-A[v][i + 1, 0] / 2 for v in R] for i in R]
    V = [[(L[i + 1, 0] * da[v] - 2 * area * d[v][i + 1, 0]) / 4 for v in R] for i in R]
    out = Counter()
    for u, v in combinations(R, 2):
        C = (A[u] * d[v] - A[v] * d[u]) / 4
        assert blocks[u] == blocks[v] or C == M(5, 5)
        if blocks[u] != blocks[v]:
            continue
        c = blocks[u]
        x, y = [k for k in R if k not in (u, v)]
        for i, j in combinations(R, 2):
            p, q = [k for k in R if k not in (i, j)]
            h = C[i + 1, j + 1] * sign((i, j, p, q)) * sign((u, v, x, y))
            out[c, 1] += 72 * area * h * (z[p][x] * z[q][y] - z[p][y] * z[q][x])
            out[c, 2] += (
                16
                * h
                * (
                    V[p][x] * z[q][y]
                    - V[p][y] * z[q][x]
                    + z[p][x] * V[q][y]
                    - z[p][y] * V[q][x]
                )
            )
    out[-1, 0] = 72 * area * M(z).det()
    for i in R:
        W = z.copy()
        W[i] = V[i]
        out[-1, 1] += 48 * M(W).det()
    if corner:
        assert not any(
            val
            for (c, r), val in out.items()
            if (c < 0 and r == 0) or (c >= 0 and r == 1)
        )
    return {p: v for p, v in out.items() if v}


def verify(T):
    """Compare with the original normalized Pfaffian at three scale tuples."""
    _, Y, W, dW = coordinates(6, T)
    term, corner, basis, ineq = split(T, Y, W)
    sizes = tuple(map(len, basis))
    J = range(len(basis))
    initial = test_data(T, Y, basis, term, [Q(1) for j in J])
    form = expand(*initial[:-1], corner)
    G = initial[0].inv()
    sigma = [(G * lap(diags(T), basis[j][0], range(3, 8)) * G)[0, 0] for j in J]
    assert sum(sigma) == G[0, 0] and all(sigma[j] > 0 for j in range(term + 1))
    if corner:
        assert not sigma[-1]
    for run in range(3):
        lam = [Q(run + 1) ** (term - j) for j in J]
        L, d, indices, area, da, actual = (
            initial if not run else test_data(T, Y, basis, term, lam)
        )
        f = sum(sigma[j] / lam[j] for j in J)
        assert f == L.inv()[0, 0]
        assert L.det() == initial[0].det() * prod(lam[j] ** sizes[j] for j in J)
        expected = sum(
            x * f**r * (lam[c] if c >= 0 else 1) for (c, r), x in form.items()
        )
        if corner:
            expected *= lam[-1]
        assert actual == expected, (actual, expected, sizes)
    return (
        sizes,
        corner,
        form,
        ineq,
        sigma,
        frame_sign(T, Y, W, term, basis),
        initial[0].det(),
    )


def cases():
    for k, T in enumerate(tri(5)):
        seps = separator_sets(T)
        for r in range(3, 8):
            if classify(seps, r) not in ("strict", "corner"):
                continue

            def f(i):
                return r if i == 3 else 3 if i == r else i

            yield k, r, key(tuple(tuple(map(f, u)) for u in T))


def frame_sign(T, Y, W, term, basis):
    E = diags(T)
    chart = [[W[e] for e in E]] + [
        [v[e] for e in E]
        for j, b in enumerate(basis)
        for l, v in enumerate(b)
        if j != term or l > 0
    ]
    rows = [
        [Y[x + y - i][u] - Y[i][u] if i in (x, y) else 0 for x, y in E]
        for u in range(2)
        for i in range(3, 8)
    ]
    d = M(chart + rows).det()
    assert d
    return orientation(T) * (1 if d > 0 else -1)


def cone(d):
    # Intersect the homogeneous chamber with its first coordinate fixed.
    n = len(next(iter(d.values())))
    test = {tuple(c for c in row) for row in d.values() if any(x < 0 for x in row)}
    test.update(tuple(Q(int(i == j)) for i in range(n)) for j in range(n))
    rows = sorted(test)
    corners = set()
    for eq in combinations(rows, n - 1):
        A = M([[int(i == 0) for i in range(n)]] + list(eq))
        if A.det():
            B = A.inv()
            v = tuple(B[j, 0] for j in range(n))
            if all(sum(a * b for a, b in zip(row, v)) >= 0 for row in rows):
                corners.add(v)
    corners = sorted(corners)
    for v in corners:
        assert v[0] == 1 and all(v[j] > 0 or not v[j + 1] for j in range(n - 1))
    facets = [
        frozenset(
            i for i, v in enumerate(corners) if sum(x * y for x, y in zip(row, v)) == 0
        )
        for row in rows
    ]

    @cache
    def triangulate(indices):
        rank = M([corners[i] for i in sorted(indices)]).rank()
        if len(indices) == rank:
            return [tuple(sorted(indices))]
        j = min(indices)
        out = []
        for f in sorted(
            {f & indices for f in facets if j not in f}, key=lambda s: sorted(s)
        ):
            if (
                len(f) >= rank - 1
                and M([corners[i] for i in sorted(f)]).rank() == rank - 1
            ):
                out.extend((j, *face) for face in triangulate(f))
        assert out
        return out

    cones = []
    for s in triangulate(frozenset(range(len(corners)))):
        ray = tuple(corners[i] for i in s)
        assert len(ray) == n and M(ray).det()
        cones.append(ray)
    return cones


@cache
def exponents(sizes, corner, block):
    d = len(sizes) - 1
    t = d - int(corner)
    e = [
        Q(2 * int(i == block) + 2 * int(corner and i == d) - m, 2)
        for i, m in enumerate(sizes)
    ]
    e[t] -= sum(e)
    assert sum(e) == 0
    return tuple(e)


@cache
def lower(lengths, e):
    # Check all sector moment exponents, once per signature of a simplex.
    n = len(e)
    bound = Q(n)
    for order in permutations(lengths):
        for j in range(1, n):
            absent = max(order[:j])
            beta = n - j - (n - absent) + sum(e[absent:])
            assert beta > 0
            bound = min(bound, beta)
    return bound


def elementary(form, d, sigma, sizes, corner):
    # Scale integral with 1/sqrt(det L) omitted. With a strict ancestor
    # and first size 1 use sqrt(B*Sigma_B) and asinh(sqrt(B*v/u))/sqrt(v).
    # With first size 4 use sqrt(Sigma_B) and sqrt(Sigma_0).
    # With a corner use sqrt(B).
    B = min(x / (-y) for x, y in d.values() if y < 0)
    assert B > 1
    if corner:
        return [
            B,
            sigma[0],
            2 * sum(val * sigma[0] ** r for (_, r), val in form.items()),
        ]
    v, u = sigma
    h = u + B * v
    A = Q()
    C = Q()
    for (i, r), val in form.items():
        a = exponents(sizes, corner, i)[1]
        if a == Q(1, 2):
            # I_r = sqrt(Bh) h^(r-1)/r + (2r-1)u I_(r-1)/(2r).
            p, t = Q(), Q(2)
            slope = Q(1)
            for j in range(1, r + 1):
                f = (2 * j - 1) * u / (2 * j)
                slope = (
                    (h + B * v) * h ** (j - 1) / 2 + B * (j - 1) * v * h ** (j - 1)
                ) / j + f * slope
                assert slope == h**j
                p, t = h ** (j - 1) / j + f * p, f * t
            A += val * p
            C += val * t
        else:
            a = int(a)
            slope = Q()
            for m in range(a):
                f = comb(a - 1, m) * (-u) ** (a - 1 - m) / v**a
                z = Q(2 * m + 2 * r + 1, 2)
                A += val * f * h ** (m + r) / z
                C -= val * f * u ** (m + r) / z
                slope += f * v * h ** (m + r)
            assert slope == B ** (a - 1) * h**r
    return [B, v, u, A, C]


def weights(T):
    s, c, form, d, sigma, orient, det = verify(T)
    scales = cone(d)
    signatures = {
        tuple(sorted(sum(x > 0 for x in ray) for ray in simplex)) for simplex in scales
    }
    b = min(
        lower(signature, exponents(s, c, i))
        for signature in signatures
        for i, r in form
    )
    primitive = elementary(form, d, sigma, s, c) if len(s) == 2 else []
    return s, c, form, orient, len(scales), b, primitive, det


def coefficients():
    for j in range(19):
        terms = [
            Q(2 ** (r + 2) * factorial(r + 1), prod(range(1, 2 * r, 2)))
            * (-1) ** (j - r)
            for r in range(j + 1)
        ]
        alpha = sum(comb(j, r) * v for r, v in enumerate(terms))
        assert alpha == Q(12 * (-1) ** j, (2 * j - 1) * (2 * j - 3))
        if j:
            beta = sum(comb(j - 1, r - 1) * terms[r] for r in range(1, j + 1))
            assert beta == Q(-48 * (-1) ** j, (2 * j - 1) * (2 * j - 3) * (2 * j - 5))


def main():
    coefficients()
    cases_by_type = Counter()
    stacked = Counter()
    detail = []
    controls = {}
    for k, r, T in cases():
        s, c, form, orient, count, beta, primitive, det = weights(T)
        label = "".join(map(str, s)) + ("c" if c else "s")
        cases_by_type[label, count, str(beta)] += 1
        if len(s) == 5:
            assert list(form) == [(-1, int(c))]
            sign = 1 if next(iter(form.values())) * orient > 0 else -1
            assert sign == 2 * int(c) - 1
            stacked[sign] += 1
        row = [
            k,
            r,
            label,
            orient,
            count,
            str(beta),
            [(i, j, str(v)) for (i, j), v in sorted(form.items())],
            list(map(str, primitive)),
            str(det),
        ]
        detail.append(row)
        controls.setdefault(label, row)
    assert len(detail) == 411 and stacked == {-1: 81, 1: 81}
    return dict(
        test_count=3 * len(detail),
        signature=sorted(cases_by_type.items()),
        signed_stacked=sorted(stacked.items()),
        controls=controls,
        digest=sha256(json.dumps(detail).encode()).hexdigest(),
    )


if __name__ == "__main__":
    print(json.dumps(main(), indent=2))
