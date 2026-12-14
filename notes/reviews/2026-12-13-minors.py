"""Independent transfer check on fixed-current theta numerators modulo 1009."""

from itertools import combinations
from math import prod
from pathlib import Path
import sys, json
from random import Random
from hashlib import sha256
import numpy as np

D = (
    Path(__file__).resolve().parents[2]
    / "explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms"
)
sys.path.insert(0, str(D))
import pointwise as pw

sys.path.pop(0)
P = pw.P
G = 17


def fixture(num):
    a, b, c = np.eye(3, dtype=int)
    if num == 0:
        pairs = [(a, c), (b, c), (a + c, c), (a, c), (b, c), (b, c)]
    elif num == 1:
        pairs = [(a, b), (b, c), (c, a)] * 2
    else:
        pairs = [
            (a + 2 * b, c),
            (3 * b - c, a),
            (a + b + c, a - b),
            (a - 3 * b + c, b + c),
            (a + 2 * c, b),
            (a - b + c, c),
        ]
    mm = np.zeros((10, 5), dtype=int)
    vv = np.zeros((10, 5), dtype=int)
    ff = np.zeros((10, 5), dtype=int)
    mm[:4, :2] = [(1, 0), (0, 1), (2, 3), (-3, -4)]
    vv[:4, 0] = mm[:4, 1]
    vv[:4, 1] = -mm[:4, 0]
    ff[1:4, 2:] = np.eye(3, dtype=int)
    for i, (q, u) in enumerate(pairs, 4):
        mm[i, 2:] = q
        ff[i, 2:] = u
        vv[i, 2:] = np.cross(q, u)
    if num == 2:
        mm[:3, 2:] = [(1, -1, 2), (2, 3, -1), (-1, 0, -2)]
    mm[3] = -mm.sum(axis=0) + mm[3]
    assert not any(mm.sum(axis=0)) and not any((vv * mm).sum(axis=1))
    return mm, vv, ff


def graph(shape, m, perm, times):
    paths = []
    ends = []
    k = 0
    col = []
    z = 0
    for n, ab in zip(map(int, shape), [(1, 0), (1, 1), (0, 1)]):
        labels = perm[k : k + n - 1]
        ids = [0, *[j + 1 for j in labels], 11]
        ends.extend(zip(ids, ids[1:]))
        pp = m[labels]
        col.extend(np.array([ab[0] * v, ab[1] * v]).ravel() for v in pp)
        pref = np.vstack([np.zeros((1, 5), dtype=int), pp.cumsum(axis=0)])
        part = times[z : z + n]
        paths.append((pref, part))
        k += n - 1
        z += n
    # Solve the three path Kirchhoff equations at integral positive times.
    weights = [pow(int(sum(tt)), -1, P) for _, tt in paths]
    if not sum(weights) % P:
        return None
    ww = pow(sum(weights), -1, P)
    off = [(tt @ pref) % P for pref, tt in paths]
    drop = ww * sum(w * b for w, b in zip(weights, off)) % P
    y = np.vstack([(x + w * (drop - b)) % P for w, b, (x, _) in zip(weights, off, paths)])
    vs = [[] for _ in range(12)]
    for e, (i, j) in enumerate(ends):
        vs[i].append((e, 1))
        vs[j].append((e, -1))
    for i in range(10):
        vs[i + 1].append((13 + i, 1))
    p = np.vstack([-y, m])
    for flags in vs:
        assert not any(sum(s * p[e] for e, s in flags) % P)
    if any(pw.mat([p[e] for e, s in flags]).rank() != 2 for flags in vs):
        return None
    return vs, p, pw.det(*col)


def charts(p, flag, rng):
    # Type zero selects the given potential, type one the given vector.
    u, f = flag
    while True:
        c = np.array([[rng.randrange(P) for _ in range(5)] for _ in range(4)])
        if u is not None:
            a = int(np.flatnonzero(u)[0])
            dual = pow(int(u[a]), -1, P)
            c[:, a] = (c[:, a] + dual * (np.array([1, 0, 0, 0]) - c @ u)) % P
        elif f is not None:
            c[0] = f
        rho = pw.det(p, *c)
        if rho:
            w = np.array(pw.mat([*c, p]).inv().tolist(), dtype=int).T[:4]
            if u is not None:
                assert np.array_equal(w[0], u % P)
            return rho, c, w


def direct(vs, p, v, f, sel, rng):
    for _ in range(60):
        ch = [
            charts(
                q,
                (
                    (None, None)
                    if i < 13
                    else (v[i - 13], None) if i - 13 in sel else (None, f[i - 13])
                ),
                rng,
            )
            for i, q in enumerate(p)
        ]
        if all(pw.form(t, p, ch) for t in vs):
            break
    else:
        return None
    a, body, rho = pw.matrix(vs, p, ch)
    # Each normalized vertex quadratic carries g^{-1} and the constant carries g.
    a = a * pow(G, -1, P) % P
    obs = [*range(13), *(13 + i for i in sel)]
    ix = [3 * i + j for i in obs for j in range(3)]
    r = a[np.ix_(ix, ix)]
    pf = pw.pfaffian(r)
    assert pf * pf % P == int(pw.mat(r).det())
    return int(pf * body * pow(G, 12, P) * prod(G * rho[e] for e in obs) % P)


def verify(shape, num):
    m, v, f = fixture(num)
    rng = Random(917 + int(shape) * 31 + num)
    for i in range(300):
        perm = rng.sample(range(10), 10)
        times = np.array([rng.randint(1, 30) for _ in range(13)])
        data = graph(shape, m, perm, times)
        if data is None:
            continue
        vs, p, d = data
        val = direct(vs, p, v, f, (0,), rng)
        if val is None or (num and (not val or not d)):
            continue
        counts = []
        digest = sha256()
        for k in (1, 2, 3):
            nz = 0
            for S in combinations(range(4, 10), k):
                minor = pw.det(*m[list(S), 2 : k + 2])
                expected = (-1) ** (k * (k + 1) // 2) * minor * val % P
                actual = direct(vs, p, v, f, tuple(range(k + 1)) + S, rng)
                assert actual is not None
                assert actual * G**k % P == expected, (
                    shape,
                    num,
                    k,
                    S,
                    actual,
                    minor,
                    expected,
                )
                digest.update((str(S) + str(actual) + "\n").encode())
                nz += bool(actual)
            counts.append(nz)
        return dict(
            fixture=num,
            shape=shape,
            trial=i + 1,
            scalar_determinant=d,
            base=val,
            nonzero=counts,
            sha256=digest.hexdigest(),
        )
    raise AssertionError("No admissible test point")


if __name__ == "__main__":
    print(
        json.dumps(
            [verify(t, n) for n in (0, 1, 2) for t in ("166", "256", "346", "355", "445")],
            indent=2,
        )
    )
