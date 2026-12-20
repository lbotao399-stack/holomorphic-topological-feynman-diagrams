"""Exact integrated differential via momentum-frame reduction."""

from itertools import combinations, product
from pathlib import Path
from random import Random

import flint
from frame import basis, sectors, tags, words


def lin(*pairs):
    return tuple(
        sum(c * i for (c, v), i in zip(pairs, coord))
        for coord in zip(*(v for c, v in pairs))
    )


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def vec(n, i):
    return tuple(int(i == j) for j in range(n))


def cross(u, v):
    return tuple(u[i] * v[j] - u[j] * v[i] for i, j in ((1, 2), (2, 0), (0, 1)))


def det(P):
    return dot(P[0], cross(P[1], P[2]))


def mat(R, u):
    e, h, f = R
    return h * u[0] + e * u[1], f * u[0] - h * u[1]


def skew(u, v):
    return u[0] * v[1] - u[1] * v[0]


def comm(a, b):
    e, h, f = a
    i, k, j = b
    return 2 * (h * i - k * e), e * j - f * i, 2 * (f * k - j * h)


def elem(k, i):
    if k == 2:
        return vec(3, i // 2), vec(2, i % 2)
    return vec(3, i), None


def bracket(k, l, p, q, L, R):
    """Twice the signed Lie bracket on ordered input species."""
    v, u = L
    w, t = R
    if k == 0:
        if l == 0:
            yield 0, (lin((2 * dot(v, q), w), (-2 * dot(w, p), v)), None)
        elif l == 1:
            yield 1, (lin((2 * dot(v, q), w)), None)
        else:
            yield 2, (lin((2 * dot(v, q) - dot(v, p), w), (2 * dot(v, w), p)), t)
    elif k == 1:
        if l == 1:
            yield 1, (lin((2, comm(v, w))), None)
        else:
            yield 2, (w, lin((2, mat(v, t))))
    else:
        z = cross(v, w)
        yield 0, (lin((-2 * skew(u, t), z)), None)
        # Normal degree-one field as a matrix, then project to its traceless part.
        a, b = dot(p, z), dot(q, z)
        y1 = lin((2 * b * t[0], u), (-2 * a * u[0], t))
        y2 = lin((2 * b * t[1], u), (-2 * a * u[1], t))
        M = (-y1[1], y1[0], -y2[1], y2[0])
        trace = M[0] + M[3]
        assert trace == 2 * skew(u, t) * (a + b)
        yield 1, ((M[1], M[0] - trace // 2, M[2]), None)


def tensors(sec, pp, pol, table):
    P = pp[:3]
    delta = det(P)
    r = sec[-1]
    assert delta
    co = tuple(cross(P[(i + 1) % 3], P[(i + 2) % 3]) for i in range(3))
    out = []
    for (v, u), k in zip(pol, tags(sec)):
        if k == 0:
            out.append(tuple(dot(v, w) for w in P))
        elif k == 1:
            out.append(v)
        else:
            out.append(tuple(dot(w, v) * c for w, c in product(co, u)))
    ans = []
    for b in table[sec]:
        y = 0
        for (i, j, l, m), a in b.items():
            y += a * out[0][i] * out[1][j] * out[2][l] * out[3][m]
        if r == 4:
            y, t = divmod(y, delta)
            assert not t
        if not r:
            y *= delta
        ans.append(y)
    return ans


def primitive(sec, pp, pol):
    if sec[-1] != 2:
        return (0, 0)
    _p, q, r = pp
    (x, _), (alpha, u), (beta, v) = pol
    z = det((alpha, q, r)) * det((beta, q, r))
    if sec[0]:
        return z * skew(u, v) * (dot(x, q) - dot(x, r)), 0
    return 0, z * skew(u, mat(x, v))


def pairs(sec):
    kind = tags(sec)
    n = len(kind)
    for i, j in combinations(range(n), 2):
        # Move the selected pair to the front in their original order.
        l = tuple(x for x in range(n) if x != i and x != j)
        inv = sum(b < a and (kind[a] != 2 or kind[b] != 2) for a in (i, j) for b in l)
        sign = (-1) ** inv
        yield i, j, l, sign


def differential(sec, pp, pol, table):
    kt = tags(sec)
    offsets = {}
    n = 0
    for sh, b in table.items():
        offsets[sh] = n
        n += len(b)
    out = [0] * n if len(pp) == 5 else [0, 0]
    for i, j, l, s in pairs(sec):
        for k, w in bracket(kt[i], kt[j], pp[i], pp[j], pol[i], pol[j]):
            c = sum(kt[h] < k for h in l)
            a = l[:c] + (i,) + l[c:]
            kk = tuple(kt[h] if h != i else k for h in a)
            sh = tuple(kk.count(t) for t in range(3))
            px = tuple(pp[h] if h != i else lin((1, pp[i]), (1, pp[j])) for h in a)
            py = tuple(pol[h] if h != i else w for h in a)
            if len(pp) == 4:
                values = primitive(sh, px, py)
                start = 0
            else:
                values = tensors(sh, px, py, table)
                start = offsets[sh]
            for u, t in enumerate(values):
                out[start + u] += s * (-1) ** c * t
    return out


def even(pp, pol, sh):
    P = Q = 0
    for t in range(1, 5):
        for subset in combinations(range(4), t):
            T = [
                [
                    sum(pol[i][0][m] * pp[i][l] for i in subset if tags(sh)[i] == 0)
                    for m in range(3)
                ]
                for l in range(3)
            ]
            e, h, f = [
                sum(pol[i][0][j] for i in subset if tags(sh)[i] == 1) for j in range(3)
            ]
            c1 = sum(T[j][j] for j in range(3))
            c2 = sum(
                T[j][j] * T[k][k] - T[j][k] * T[k][j]
                for j, k in combinations(range(3), 2)
            )
            c3 = det(T)
            b = c1 * c1 - 4 * (h * h + e * f)
            P += (-1) ** t * b * b
            Q += (-1) ** t * (c2 * b - 4 * c1 * c3)
    return [P, Q]


def projection(table):
    pp = (vec(3, 0), vec(3, 1), vec(3, 2), (-1, -1, -1))
    rows = []
    shifts = 0
    for sh, bb in table.items():
        for w in words(sh):
            pol = tuple(elem(k, i) for k, i in zip(tags(sh), w))
            e = even(pp, pol, sh) if not sh[-1] else [0, 0]
            b = [0] * shifts + [d.get(w, 0) for d in bb] + [0] * (57 - shifts - len(bb))
            rows.append(b + differential(sh, pp, pol, table) + e)
        shifts += len(bb)
    M, r = flint.fmpq_mat(rows).rref()
    assert r == 57
    return flint.fmpq_mat([row[57:] for row in M.tolist()[:57]])


def generic(rng, k):
    def seq(r):
        return tuple(rng.randrange(-4, 5) for _ in range(r))

    return seq(3), seq(2) if k == 2 else None


def witness(D):
    """An explicit nonsingular minor from the ordered exact test rows."""

    def pivots(M):
        H, r = M.rref()
        return [next(i for i, v in enumerate(row) if v) for row in H.tolist()[:r]]

    cols = pivots(D)
    rows = pivots(D.transpose())
    assert len(cols) == len(rows) == 53
    m = flint.fmpz_mat([[int(D[i, j]) for j in cols] for i in rows])
    residue = int(m.det()) % 1000003
    assert residue
    print("Minor (zero-based) rows", rows)
    print("Minor columns", cols)
    print("Minor determinant modulo 1000003", residue)


def solve(table):
    rng = Random(51)
    samples = []
    for sec in sectors(5):
        for _ in range(24):
            z = rng.sample([i for i in range(-6, 7) if i and i != -1], 3)
            pp = (vec(3, 0), vec(3, 1), vec(3, 2), tuple(z), tuple(-1 - t for t in z))
            pol = tuple(generic(rng, k) for k in tags(sec))
            samples.append(differential(sec, pp, pol, table))
    D = flint.fmpq_mat(samples)
    witness(D)
    C = projection(table)
    B = flint.fmpq_mat([row[:2] for row in C.tolist()])
    G = flint.fmpq_mat([row[2:] for row in C.tolist()[:11]])
    assert G.rank() == 2 and not any(i for row in B.tolist()[:11] for i in row)
    F = flint.fmpq_mat([row[:11] for row in D.tolist()])
    print("Multiplicities", [len(b) for b in table.values()])
    print("Rank of incoming", B.rank())
    print("Outgoing minor witness", D.rank())
    assert D.rank() == 53 and B.rank() == 2 and not any((D * B).entries())
    E = flint.fmpq_mat([row[11:] for row in D.tolist()])
    Y = -(F * G)
    R, r = flint.fmpq_mat([i + j for i, j in zip(E.tolist(), Y.tolist())]).rref()
    print("Rank on coefficients vanishing on even inputs", r, E.rank())
    assert r == 44 and r == E.rank()
    Z = G.tolist() + [[0, 0] for _ in range(46)]
    for row in R.tolist()[:r]:
        i = next(h for h, v in enumerate(row) if v)
        Z[i + 11] = row[-2:]
    assert not any((D * flint.fmpq_mat(Z)).entries())
    # Remove both exact directions by fixing values on two named frame rows.
    constraints = []
    for sec, w in [
        ((0, 2, 2), (0, 1, 5, 5)),
        ((2, 0, 2), (0, 0, 4, 5)),
    ]:
        constraints.append(
            [b.get(w, 0) if t == sec else 0 for t, bs in table.items() for b in bs]
        )
    constraints = flint.fmpq_mat(constraints)
    assert constraints * B == flint.fmpq_mat([[0, -4], [-2, 0]])
    lifts = flint.fmpq_mat(Z)
    lifts -= B * (constraints * B).inv() * (constraints * lifts)
    assert not any((constraints * lifts).entries())
    assert not any((D * lifts).entries())
    return lifts.tolist(), C


def save(filename):
    table = {s: basis(s) for s in sectors(4)}
    Z, C = solve(table)
    out = []
    j = 0
    C = C.tolist()
    for sec, bb in table.items():
        for w in words(sec):
            coeff = [0, 0, 0, 0]
            for i, b in enumerate(bb, j):
                coeff = [x + v * b.get(w, 0) for x, v in zip(coeff, Z[i] + C[i][:2])]
            assert all(int(v) == v for v in coeff)
            out.append((*sec, *w, *map(int, coeff)))
        j += len(bb)
    print("Max tensor coefficient", max(abs(i) for o in out for i in o[7:]))
    assert len(out) == 1021 and max(abs(i) for o in out for i in o[7:]) <= 384
    with Path(filename).open("w") as f:
        for o in out:
            print(*o, file=f)


if __name__ == "__main__":
    save("frame.in")
