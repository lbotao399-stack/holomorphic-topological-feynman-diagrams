"""Integrate all marked spokes on disks with one or two interior neighbors."""

from functools import cache
import json
from hashlib import sha256
from root_scale import bounds
from math import prod, comb, factorial as fac
from itertools import combinations, permutations
from flint import fmpq as Q, fmpq_mat as M, fmpq_poly as Poly, arb, ctx
from tri import diags, tri, orientation, sign, edges
from static import structure


def weighted(C, t):
    return M([[x * y for y in row] for x, row in zip(t, C.tolist())])


@cache
def incidence(E, h):
    return M([[int(i == u) - int(i == v) for i in range(h + 3)] for u, v in E])


def full(T, r, t):
    """Rational part multiplying prod(t[:-1])/(pi^(h/2) det(L)^(5/2))."""
    h = (len(T) - 1) // 2
    assert h in (2, 4, 6)
    E = tuple(diags(T))
    C = incidence(E, h)
    L = C.transpose() * weighted(C, t)
    L1 = M([row[3:] for row in L.tolist()[3:]])
    J = L1.inv()
    j = r - 3
    Y = J * M([[-row[1], -row[2]] for row in L.tolist()[3:]])
    W = C * M([[0, 0], [1, 0], [0, 1]] + Y.tolist())
    c = M([row[3:] for row in C.tolist()[:-1]])
    R = c * J
    ids = [i for i in range(h) if i != j]

    def row(i, w):
        return [c[e, i] * w[e] for e in range(len(t) - 1)]

    F = M(
        [row(i, [R[e, j] for e in range(len(t) - 1)]) for i in ids]
        + [
            row(i, [W[e, k] for e in range(len(t) - 1)])
            for k in range(2)
            for i in range(h)
        ]
    )
    u = F.det()
    if not u:
        raise ValueError("singular")
    I = F.inv().transpose().tolist()[: h - 1]
    cT = c.transpose()
    D = [cT * weighted(c, x) for x in I]

    def V(a, b):
        x = D[a] * J * D[b]
        return x.transpose() - x

    U = {(a, b): V(a, b) for a, b in combinations(range(h - 1), 2)}
    g = 1 / J[j, j]
    q = Q(2 ** (h // 2) * fac(h // 2 - 1)) * g ** (h // 2)
    if h >= 4:
        q += (
            sum(X[ids[a], ids[b]] for (a, b), X in U.items())
            * Q(2 ** (h // 2 - 1) * fac(h // 2 - 2))
            * g ** (h // 2 - 1)
        )
    if h == 6:
        total = 0
        for a, b, c, d in combinations(range(5), 4):
            P = [(a, b, c, d, 1), (a, c, b, d, -1), (a, d, b, c, 1)]
            for i, l, m, n, sg in P:
                for v, z, y, w, s in P:
                    total += (
                        sg
                        * s
                        * (
                            U[v, z][ids[i], ids[l]] * U[y, w][ids[m], ids[n]]
                            + U[y, w][ids[i], ids[l]] * U[v, z][ids[m], ids[n]]
                        )
                    )
        q += 2 * g * total
    return -orientation(T) * (-1) ** j * u * q / Q(2 ** (h // 2))


def chart(T, r, a):
    """Last function returns sum g^(h-2-k) Q_k on arbitrary rational spokes."""
    h = (len(T) - 1) // 2
    E = diags(T)
    E0 = [e for e in E if r not in e]
    L = [i for i in range(h + 3) if tuple(sorted((r, i))) in E]
    I = [j for j in range(3, h + 3) if j != r]
    C = M([[int(i == u) - int(i == v) for i in I] for u, v in E0])
    N = C.transpose() * weighted(C, a)
    D = N.det()
    G = N.inv()
    H = [[G[k, I.index(i)] for i in L if i in I] for k in range(len(I))]

    def P(b):
        b0 = [x for i, x in zip(L, b) if i in I]
        psi = [1 + sum(x * y for x, y in zip(b0, row)) for row in H]
        f = {**{i: Q(1) for i in [0, 1, 2, r]}, **dict(zip(I, psi))}
        w = dict(zip(E0, a)) | {tuple(sorted((r, i))): x for i, x in zip(L, b)}
        t = [w[e] * f[e[0]] * f[e[1]] for e in E]
        return (
            full(T, r, t)
            * sum(b) ** (h - 1)
            * prod(t[:-1])
            / (D**2 * prod(psi) ** 2 * prod(b))
        )

    return L, D, H, P


def orbit(T, m):
    """Canonical marked disk under permutation of the three corners."""
    sides = {e: sum(F) - sum(e) for F in T for e in edges(F)}

    def canon(X):
        labels = {v: i for i, v in enumerate(X)}
        q = [X[:2]]
        seen = set()
        for u, v in q:
            j = sides.get((u, v) if sign(X) == 1 else (v, u))
            if (u, v) in seen or j is None:
                continue
            seen.add((u, v))
            if j not in labels:
                labels[j] = len(labels)
            q.extend([(u, j), (j, v)])
        assert len(labels) == (len(T) - 1) // 2 + 3
        return tuple(sorted(tuple(sorted(labels[i] for i in F)) for F in T)), labels[m]

    return min(canon(X) for X in permutations(range(3)))


def catalog(Ts):
    out = {}
    for j, T in enumerate(Ts):
        for m in structure(T)[1]:
            if sum(m in e and e[0] > 2 for e in diags(T)) <= 2:
                out.setdefault(orbit(T, m), []).append((j, m))
    return out.values()


@cache
def compositions(n, d):
    if not d:
        return ((),) if n == 0 else ()
    return tuple((i,) + z for i in range(n + 1) for z in compositions(n - i, d - 1))


@cache
def angles(h, d, e, k):
    D = 4 + 2 * k - d
    return tuple(a for a in compositions(D, d) if sum(a[:e]) <= k)


@cache
def grid(h, d, e, k):
    A = angles(h, d, e, k)
    b = [tuple(1 + i for i in t[:-1]) + (1,) for t in A]
    return b, M([[prod(x**g for x, g in zip(row, a)) for a in A] for row in b]).inv()


def calculate(T, m, v):
    """Interpolate all polynomials at fixed deleted lengths and integrate exterior b."""
    h = (len(T) - 1) // 2
    L, D, H, P = chart(T, m, v)
    d = len(L)
    e = sum(i < 3 for i in L)
    assert d - e in (1, 2)
    if not all(len(set(c)) == len(c) for c in zip(*H)):
        raise ValueError("repeated")
    if d - e == 2 and not all(x != y for x, y in H):
        raise ValueError("constant")
    a, b = bounds(T, m)
    axis = M(
        [
            [Q(i + 1) ** (h + 2 + k - d) for k in range(a, b + 1)]
            for i in range(b - a + 1)
        ]
    ).inv()
    vals = {
        row: (
            axis * M([[P([Q(x * i) for x in row])] for i in range(1, b - a + 2)])
        ).entries()
        for row in grid(h, d, e, b)[0]
    }
    output = {}
    pols = {}
    for k in range(a, b + 1):
        B, F = grid(h, d, e, k)
        entries = (
            F * M([[vals[row][k - a] / sum(row) ** (h - 2 - k)] for row in B])
        ).entries()
        output[k] = {row: x for row, x in zip(angles(h, d, e, k), entries) if x}
        if not output[k]:
            raise ValueError("empty")
        pol = Poly([])
        for row, x in output[k].items():
            w = sum(row[:e]) + e
            x *= prod(fac(z) for z in row[:e]) / prod(
                Q(2 * k + 7 - 2 * i, 2) for i in range(1, w + 1)
            )
            f = Poly([0, 1])
            pol += x * (f ** row[e] * (1 - f) ** row[-1] if d - e == 2 else 1)
        pols[k] = pol
    point = list(map(Q, range(2, d + 2)))
    assert P(point) == sum(
        x * sum(point) ** (h - 2 - k) * prod(b**z for b, z in zip(point, row))
        for k, val in output.items()
        for row, x in val.items()
    )
    return D, H, pols, output


def beta(k, b):
    """Gamma(k+1/2) Gamma(b-k-1/2)/(pi Gamma(b))."""

    def ga(q):
        return (
            prod(Q(1 + 2 * i, 2) for i in range(q))
            if q >= 0
            else 1 / prod(Q(1 + 2 * i, 2) for i in range(q, 0))
        )

    return Q(1) * ga(k) * ga(b - k - 1) / fac(b - 1)


def pieces(H, W, i):
    """Exact partial fractions at pole i, evaluated by real ball arithmetic."""
    m = len(H)
    if len(H[0]) == 1:
        G = [Poly([x[0]]) for x in H]
        u = Poly([1])
    else:
        u = Poly([Q(-H[i][1], H[i][0] - H[i][1]), 1 / (H[i][0] - H[i][1])])
        G = [Poly([y, x - y])(u) for x, y in H]
    z = G[i]
    ds = [z - x for j, x in enumerate(G) if i != j]
    den = prod((D**5 for D in ds), start=Poly([1]))
    num = Poly([])
    for b in range(1, 4):
        c = Poly([])
        other = [x for j, x in enumerate(G) if i != j]
        for r in compositions(3 - b, m - 1):
            c += prod(
                comb(a + 2, 2) * (-g) ** a * (z - g) ** (2 - a)
                for a, g in zip(r, other)
            )
        num += c * sum(
            beta(k, b) * z ** (3 * (m - 1) - k) * pol(u) for k, pol in W.items()
        )
    if len(H[0]) == 1:
        return arb(num(0) / den(0)) / arb(z(0)).sqrt()
    num *= 2 * u[1]
    left, right = map(lambda x: arb(x).sqrt(), reversed(H[i]))
    p, res = divmod(num, den)
    roots = {-d[0] / d[1] for d in ds if d.degree() == 1}
    R = sum(
        q * (right ** (2 * k + 1) - left ** (2 * k + 1)) / (2 * k + 1)
        for k, q in enumerate(p)
    )
    check = p * den
    X = Poly([0, 1])
    for g in roots:
        v = den(X + g)
        r = next(k for k, c in enumerate(v) if c)
        val = res(X + g)
        f = v // X**r
        if g > 0:
            a = arb(g).sqrt()
            J = abs(((right - a) * (left + a)) / ((right + a) * (left - a))).log() / (
                2 * a
            )
        if g < 0:
            a = arb(-g).sqrt()
            J = ((right / a).atan() - (left / a).atan()) / a
        coeff = []
        for k in range(r):
            coeff.append(
                (val[k] - sum(f[k - j] * w for j, w in enumerate(coeff))) / f[0]
            )
        for k, q in enumerate(reversed(coeff), 1):
            check += q * (den // (X - g) ** k)
            if g == 0:
                J = (right ** (1 - 2 * k) - left ** (1 - 2 * k)) / (1 - 2 * k)
            elif k > 1:
                J = (
                    (3 - 2 * k) * J
                    - right / (right**2 - g) ** (k - 1)
                    + left / (left**2 - g) ** (k - 1)
                ) / (2 * (k - 1) * g)
            R += q * J
    assert check == num
    return R


def evalstar(T, m, v):
    D, H, W, P = calculate(T, m, v)
    z = sum(pieces(H, W, i) for i in range(len(H)))
    h = (len(T) - 1) // 2
    return z / arb(D).sqrt() / arb.pi() ** (h // 2 - 1), P


def test(h, Ts, g):
    j, m = g[0]
    T = Ts[j]
    d = sum(m in edge for edge in diags(T))
    p = sum(m in edge and edge[0] > 2 for edge in diags(T))
    for seed in range(1024):
        v = (
            list(range(1, 3 * h - d + 1))
            if seed == 0
            else [
                int(sha256(f"{seed},{i}".encode()).hexdigest(), 16) % 41 + 1
                for i in range(3 * h - d)
            ]
        )
        try:
            val, out = evalstar(T, m, v)
            if not (val > 0 or val < 0):
                raise ValueError("zero")
            z = (val * 10**60).floor().unique_fmpz()
            assert z is not None, val
            hashes = sha256()
            for k, w in out.items():
                for row, x in sorted(w.items()):
                    hashes.update(f"{k},{row},{x}\n".encode())
            return [
                j,
                m,
                len(g),
                d,
                p,
                seed,
                list(map(len, out.values())),
                hashes.hexdigest(),
                int(z),
            ]
        except ValueError:
            pass
    raise RuntimeError((h, j, m))


if __name__ == "__main__":
    ctx.prec = 512
    data = {}
    for h in [2, 4, 6]:
        Ts = tri(h)
        groups = catalog(Ts)
        assert all(len(g) <= 6 for g in groups)
        rows = [test(h, Ts, g) for g in groups]
        data[h] = rows
    print(json.dumps(data, indent=2))
