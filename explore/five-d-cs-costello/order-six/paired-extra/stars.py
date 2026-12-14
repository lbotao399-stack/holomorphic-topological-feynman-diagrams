"""An exposed face at core 28 and its undeformed 14-dimensional period."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product, combinations
import json
from math import factorial as fact, comb, prod
from flint import fmpq_poly, fmpq, fmpz_mpoly_ctx

from periods import Core, GRAPHS, LABELS, IDX, FOUR, multiply, endpoints
from leading import panel

q = Q(15, 2)


def tied(c, P, w, z):
    # Compute lower costs in all six channels and the exact
    # leading polynomial in the sole contributing channel.
    S, W, tree, test = P
    vals = {K: sum(w[i] for i in K) for K in c.det}
    u = min(vals.values())
    uc = sum(prod(z[j] for j in K) for K, v in vals.items() if v == u)
    assert uc
    h = {}
    for p, L in W.items():
        r = min(sum(w[t] for t in D) for D, v in L)
        h[p] = r, sum(
            prod(z[t] for t in D) * v for D, v in L if sum(w[t] for t in D) == r
        )

    @cache
    def met(K):
        if not K:
            return (0, 1)
        scores = Counter()
        for l in range(1, len(K)):
            t, v = h[K[0], K[l]]
            p, r = met(K[1:l] + K[l + 1 :])
            scores[t + p] += v * r
        k = min(scores)
        return k, scores[k]

    pos = {}
    for m, v0 in tree.items():
        pos[m] = {}
        for e, L in v0.items():
            r = min(vals[K] for K, v in L)
            F = [0] * 3
            for K, v in L:
                if vals[K] == r:
                    t = prod(z[j] for j in K)
                    for j in range(3):
                        F[j] += v[j] * t
            pos[m][e] = r, F
    ans = {}
    for key, (a, b, den, tab, signs, sigma) in test.items():
        coeff = 0
        n = 0
        x, y = pos[a], pos[b]

        def one(z, L):
            return sum(z[l][0] for l in L)

        cx = {I: one(x, I) for I in FOUR if all(j in x for j in I)}
        cy = {I: one(y, I) for I in FOUR if all(j in y for j in I)}
        target = min(
            met(K)[0] + cx[I] + cy[J] for I, J, K, d in signs if I in cx and J in cy
        )
        cost = target - 6 * u + sum(w[j] for j in a + b) - w[14]
        for I, J, K, d in signs:
            if not I in cx or not J in cy:
                continue
            k, hv = met(K)
            k += cx[I] + cy[J]
            if k > target:
                continue
            n += 1
            if cost > -4000:
                continue
            A = multiply(x[l][1] for l in I)
            B = multiply(y[l][1] for l in J)
            coeff += (
                hv
                * d
                * sum(
                    sum(A[j] * v for j, v in g) * sum(B[j] * v for j, v in y1)
                    for g, y1 in tab
                )
            )
        ans[key] = [cost, n]
        if cost > -4000:
            continue
        assert key == (176, (0, 3, 1, 2)) and cost == -4000
        num = -sigma * coeff * prod(z[i] for i in a + b)
        mm, r = divmod(num, uc**6 * z[14])
        assert not r
        face = {a: Q(int(b), 8 * den) for a, b in mm.to_dict().items()}
    return ans, face


def face_data():
    z = fmpz_mpoly_ctx.get([f"t{i}" for i in IDX]).gens()
    L = [v for v in LABELS if GRAPHS[v[0]]["core"] == 28]
    c = Core(endpoints(176))
    assert all(endpoints(i) == c.edges for i, w, r in L)
    P = panel(c, L)
    w = [
        1000 * (int(i in [0, 1, 2, 5, 8, 11]) - int(i in [13, 14]))
        + int(i in [3, 4, 12])
        for i in IDX
    ]
    costs, face = tied(c, P, w, z)
    assert check_tree(c)
    sign = {j: Q(val) for j, val in L[0][2]}
    assert sign == {2: -504, 4: -10}
    assert len(face) == 15
    for j, l in product(range(5), range(3)):
        a = (0, j, 6 - j, 0, 0, 0, l + 2, 4, 0, 4 - l, 4, 0, 0, 5, 5)
        assert face[a] == -Q(comb(4, j) * comb(2, l), 3840)
        assert sum(x * y for x, y in zip(a, w)) == -4000
    return (
        dict(
            cotrees=c.U,
            minimum=[[i, w, *costs[i, tuple(w)]] for i, w, r in L],
            monomials=[[list(map(int, a)), str(v)] for a, v in sorted(face.items())],
        ),
        sign,
    )


def check_tree(c):
    # Index -1 denotes the link 02 after fusion. Expand the
    # tree polynomial of the dual and compare every cotree.
    edges = {
        -1: (0, 2),
        3: (1, 2),
        4: (0, 1),
        6: (3, 5),
        7: (0, 5),
        8: (0, 3),
        9: (3, 4),
        10: (2, 4),
        11: (2, 3),
        12: (1, 3),
        13: (1, 4),
        14: (1, 5),
    }
    assert list(edges.values()) == list(links(4))
    cnt = Counter()
    for I in combinations(edges, 5):
        seen = {0}
        for _ in range(5):
            for i in I:
                a, b = edges[i]
                if a in seen or b in seen:
                    seen.update((a, b))
        if len(seen) != 6:
            continue
        if -1 in I:
            for e in [(0, 1), (0, 2), (1, 5), (2, 5), (1, 2)]:
                cnt[tuple(sorted(e + I[1:]))] += 1
        else:
            for e in [(1,), (2,)]:
                cnt[tuple(sorted(e + I))] += 1
    return cnt == Counter({k: 1 for k in c.det})


def gamma(x):
    x = Q(x)
    assert x > 0 and x.denominator <= 2
    if x.denominator == 1:
        return Q(fact(int(x) - 1)), 0
    n = int(x)
    return Q(fact(2 * n), 4**n * fact(n)), 1


def ratio(a, b, half):
    x = Q(1)
    z = 0
    for t in a:
        y, w = gamma(t)
        x *= y
        z += w
    for t in b:
        y, w = gamma(t)
        x /= y
        z -= w
    assert z == half, (z, half)
    return x


def adds(a, b, m=Q(1)):
    return tuple(x + m * y for x, y in zip(a, b))


def scale(a, m):
    return tuple(x * m for x in a)


zero = (Q(0),) * 3


# components 1,log 2,pi^2
def plus(k):
    assert k > 0
    if k == 1:
        return Q(0), Q(1), Q(0)
    return (1 - Q(1, 2 ** (k - 1))) / (k - 1), Q(0), Q(0)


def basic(sign, k, m):
    if sign == 0:
        return ((Q(1, (1 - k) ** (m + 1)) if k != 1 else Q(0)), Q(0), Q(0))
    if sign == 1:
        if m == 0:
            return plus(k)
        if k == 1:
            return (Q(0), Q(0), Q(1, 12))
        vals = zero
        for r in range(1, k):
            vals = adds(vals, plus(r), Q(1, k - 1))
        return vals
    assert sign == -1
    if m == 0:
        return ((Q(1, 1 - k) if k != 1 else Q(0)), Q(0), Q(0))
    if k == 1:
        return (Q(0), Q(0), Q(1, 6))
    n = k - 1
    return ((Q(1, n) - sum(Q(1, d) for d in range(1, n))) / n, Q(0), Q(0))


def uintegral(terms, m):
    # t^i (1-t)^j (1+t)^k
    roots = (0, 1, -1)
    p = [fmpq_poly(v) for v in ([0, 1], [1, -1], [1, 1])]
    ex = [max([0] + [-key[j] for key in terms]) for j in range(3)]
    a = fmpq_poly([])
    for key, c in terms.items():
        a += prod(x ** (j + v) for x, j, v in zip(p, key, ex)) * fmpq(
            c.numerator, c.denominator
        )
    r = zero
    for i, sign in enumerate((0, -1, 1)):
        root = roots[i]
        b = prod(p[j] ** ex[j] for j in range(3) if j != i)
        while ex[i]:
            y = a(root) / b(root)
            r = adds(r, basic(sign, ex[i], m), Q(str(y)))
            a, v = divmod(a - b * y, p[i])
            assert not v
            ex[i] -= 1
    for k, t in enumerate(a.coeffs()):
        r = adds(r, basic(0, -k, m), Q(str(t)))
    return r


@cache
def J(a, b, c):
    assert b >= 0 and a > 0 and c > 0
    # u^6(1+u)^(6-c) [v(1-v)]^6 /(A^a B^b)
    pieces = [defaultdict(Q), defaultdict(Q)]

    def emit(x, y, z, term):
        # x,y,z exponents u,1+u,1+2u. term = S^-k for S distance
        x += 6
        y += 6 - c
        k, coef = term
        if k == 1:
            pieces[1][x, -x - y - z - 2, z] += coef
        else:
            t = 1 - k
            pieces[0][x, -x - y - z - 2 - t, z] += Q(coef, t)
            pieces[0][x + t, -x - y - z - 2 - t, z] -= Q(coef, t)

    for i, j in product(range(7), repeat=2):
        # A=u+v, expand (A-u)^6(1+u-A)^6
        x = 6 - i
        y = 6 - j
        r = (-1) ** (i + j) * comb(6, i) * comb(6, j)
        h = a - i - j
        if b == 0:
            emit(x, y, 0, (h, r))
        elif h <= 0:
            for d in range(1 - h):
                emit(x, y, -h - d, (b - d, r * (-1) ** d * comb(-h, d)))
        else:
            for f, g in ((h, b), (b, h)):
                for d in range(1, f + 1):
                    emit(x, y, d - f - g, (d, r * comb(f + g - d - 1, g - 1)))
    return adds(uintegral(pieces[0], 0), uintegral(pieces[1], 1))


def kernel(a):
    delta = 15 - sum(a)
    assert delta > 0
    nu = [q - delta - t for t in a]
    assert all(v.denominator == 2 for v in nu)
    w = [int(abs(v)) for v in nu]
    for j in product(*(range(v + 1) for v in w)):
        p = 6 - sum(j)
        assert p > 0
        c = prod(fact(v + r) // (fact(r) * fact(v - r)) for v, r in zip(w, j))
        yield int(nu[0] + Q(1, 2)) + j[0], int(nu[1] + Q(1, 2)) + j[1], p, c * fact(
            p - 1
        )


def tri(E, x):
    return tuple(E[tuple(sorted((i, x)))] for i in (3, 1, 2))


def split(E, v):
    J = [a + b - v for a, b in E if v in (a, b)]
    assert len(J) == 3
    N = [tuple(sorted((a, v))) for a in J]
    Z = [tuple(sorted(set(J) - {a})) for a in J]
    A = sum(E[k] for k in N)
    assert A in (15, 16)
    for choices in ([(0, 0, 0)] if A == 15 else [(1, 1, 0), (1, 0, 1), (0, 1, 1)]):
        F = {k: r for k, r in E.items() if k not in N}
        top = []
        base = []
        for k, h, j in zip(N, Z, choices):
            z = q - E[k] + j
            assert z > 0
            if h in F:
                top.extend([F[h], z])
                base.append(F[h] + z)
            F[h] = F.get(h, 0) + z
        yield F, top, base


def links(n):
    return {
        (0, 2): Q(5, 2),
        (1, 2): 1,
        (0, 1): 1,
        (3, 5): n,
        (0, 5): 5,
        (0, 3): 1,
        (3, 4): 8 - n,
        (2, 4): 5,
        (2, 3): 1,
        (1, 3): 1,
        (1, 4): 6,
        (1, 5): 6,
    }


def center():
    E = links(4)
    a = []
    b = []
    for v in [5, 4, 1]:
        ((E, c, d),) = split(E, v)
        a += c
        b += d
    assert sorted(E.values()) == [4, Q(11, 2), Q(11, 2)]
    a += [q - y for y in E.values()]
    b += [q]
    return ratio(a, b, 4)


def high():
    out = []
    for F, x, y in split(links(5), 5):
        a = tri(F, 0)
        b = tri(F, 4)
        # 4^6*4*2^(2-24)=1/256
        z = ratio(x + [F[1, 3]], y + [q, 7, 15 - sum(a), 15 - sum(b)], -1) / 256
        value = zero

        pairs = defaultdict(int)
        for X, Y in product(kernel(a), kernel(b)):
            i, j, p, c = X
            k, l, r, d = Y
            pairs[1 + i + k, 1 + j + l, p + r] += c * d

        for key, w in sorted(pairs.items()):
            value = adds(value, J(*key), z * w)
        out.append((a, b, z, len(pairs), value))
    return out


def integrate():
    # Fuse the four links to 02. Units of pi.
    weights = [
        comb(4, k) * ratio([q - 7 + k, q - 1 - k, Q(1, 2)], [7, Q(5, 2)], 2)
        for k in range(5)
    ]
    assert sum(weights) == Q(1, 2)
    # Units of pi squared for the three triangles and the paired stars.
    c = center()
    rows = high()
    total = (c, Q(0), Q(0))
    parts = []
    for a, b, z, n, v in rows:
        total = adds(total, v)
        parts.append(
            dict(
                first=list(map(str, a)),
                second=list(map(str, b)),
                multiplier=str(z),
                pairs=n,
                value=list(map(str, v)),
            )
        )
    assert total == (Q(181758788384, 246386155640625), 0, -Q(9718613, 130024440000))
    return (
        dict(
            fusion=list(map(str, weights)),
            center=str(c),
            outer=parts,
            moments=J.cache_info().misses,
            combined=list(map(str, total)),
        ),
        total,
    )


def run():
    data, weights = face_data()
    J.cache_clear()
    data["integrals"], total = integrate()
    data["physical"] = {
        j: list(map(str, scale(total, -w / 3840))) for j, w in weights.items()
    }
    return data


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
