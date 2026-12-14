"""Exact sign changes, before and after integrating out any one chord."""

from functools import cache
from itertools import combinations, permutations
from math import lcm
from flint import fmpz_mat as Z, fmpq_mat as M, fmpq
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path
import tri


def digest(x):
    return sha256(json.dumps(x, separators=(",", ":")).encode()).hexdigest()


def pairings(u):
    if not u:
        yield ()
        return
    i, *r = u
    for h, j in enumerate(r):
        for p in pairings(r[:h] + r[h + 1 :]):
            yield ((i, j), *p)


pairs = [(p, tri.sign(sum(p, ()))) for p in pairings(list(range(6)))]


@cache
def system(T):
    e = tri.diags(T)
    C = Z([[int(i == a) - int(i == b) for a, b in e] for i in range(3, 9)])
    D = Z([[int(i == a) - int(i == b) for a, b in e] for i in range(1, 3)])
    return C, D, C.tolist(), tri.orientation(T)


def cleared(T, t, mean=False):
    C, D, R, sign = system(T)
    W = Z([[t[i] * int(i == j) for i in range(18)] for j in range(18)])
    L = C * W * C.transpose()
    U = L.det()
    N = Z([[int(x * U) for x in r] for r in L.inv().tolist()])
    V = -C * W * D.transpose()
    J = C.transpose() * N * V + D.transpose() * U
    F = [
        [
            (
                (3 * V[i, a] - sum(L[i, k] for k in range(6)))
                if mean
                else int(a == 0) * V[i, 0]
            )
        ]
        + [-R[i][k] * J[k, a] for k in range(17)]
        for a in range(2)
        for i in range(6)
    ]
    H, rk = M(F).rref()
    if rk < 12:
        return 0
    pivot = [next(i for i, j in enumerate(row) if j) for row in H.tolist()]
    free = [i for i in range(18) if i not in pivot]
    h = Z([[r[j] for j in pivot] for r in F]).det()
    den = 1
    A = []
    for f in free:
        z = [0] * 18
        d = lcm(*(int(H[i, f].denominator) for i in range(12)))
        den *= d
        z[f] = d
        for i, p in enumerate(pivot):
            z[p] = -int(H[i, f] * d)
        B = Z(
            [[z[j + 1] * R[i][j] if j < 17 else 0 for j in range(18)] for i in range(6)]
        )
        A.append(B * C.transpose())
    ZB = {}
    fpf = 0
    for i, j in combinations(range(6), 2):
        g = A[i] * N * A[j]
        ZB[i, j] = (g - g.transpose()).tolist()
    for e, c in pairs:
        a, b, d = e
        for m, sg in pairs:
            for r, s, t1 in permutations(m):
                fpf += (
                    sg * c * ZB[r][a[0]][a[1]] * ZB[s][b[0]][b[1]] * ZB[t1][d[0]][d[1]]
                )
    value = fmpq(fpf * h * sign * tri.sign(free + pivot), den * t[-1] * U**9)
    assert value.denominator == 1
    return int(value)


def coefficients(y):
    """For a polynomial in Z[x] sampled at x=1,...,len(y)."""
    c = [0] * len(y)
    m = [1]
    for j in range(len(c)):
        for i, z in enumerate(m):
            c[i] += y[0] * z
        m = [a - (j + 1) * b for a, b in zip([0] + m, m + [0])]
        w = [divmod(b - a, j + 1) for a, b in zip(y, y[1:])]
        assert not any(r for q, r in w)
        y = [q for q, r in w]
    return c


def variations(c):
    signs = [v > 0 for v in c if v]
    return sum(a != b for a, b in zip(signs, signs[1:]))


def beta(T, t, i, mean=True):
    """Integer sign numerator after integrating chord i."""
    C, D, R, sign = system(T)

    def mp(z):
        return t[:i] + [z] + t[i + 1 :]

    def det(z):
        W = Z([[v * int(j == k) for j in range(18)] for k, v in enumerate(mp(z))])
        return int((C * W * C.transpose()).det())

    A = det(0)
    B = det(1) - A
    assert A > 0 and B > 0
    c = coefficients([cleared(T, mp(j), mean) for j in range(1, 7)])
    w = [3465, 630, 280, 240, 384, 1280]
    return sum(w[k] * c[k] * A**k * B ** (5 - k) for k in range(6))


def add(t, u, s):
    return [a + s * b for a, b in zip(t, u)]


def value(c, x):
    y = 0
    for z in c[::-1]:
        y = y * x + z
    return y


def bracket(c):
    """Unique positive root. Dyadic width at most 2^-18."""
    assert c[0] < 0 and c[-1] > 0 and variations(c) == 1
    a, b = Fraction(0), Fraction(1)
    while value(c, b) < 0:
        b *= 2
    while b - a > Fraction(1, 2**18):
        h = (a + b) / 2
        if value(c, h) > 0:
            b = h
        else:
            a = h
    assert value(c, a) <= 0 <= value(c, b)
    return [str(a), str(b)]


def curves(T, n, p, mean):
    c = coefficients([cleared(T, add(n, p, s), mean) for s in range(1, 29)])
    assert c[0] == cleared(T, n, mean) and c[27] == cleared(T, p, mean)
    return dict(root=bracket(c), coefficients=digest(c))


def slope(V, classes):
    # Interior s > -1/17. The fixed tails w=1+17s>0 are equivalent.
    roots = {
        988: [["4/495", "3/371"], ["3889/371", "6583/628"]],
        1095: [["0", "0"], ["66/353", "89/476"]],
        1532: [["-181/3087", "-18/307"]],
        1600: [["0", "0"]],
        1627: [["0", "0"]],
    }
    data = {}
    for i in sorted(i for v in classes.values() for i in v["disks"]):
        T = V[i]
        c = coefficients(
            [cleared(T, [17 + e * (w - 1) for e in range(18)]) for w in range(1, 29)]
        )
        assert c[0] or c[-1] or any(c)
        assert variations(c) == len(roots.get(i, []))
        for l, h in roots.get(i, []):
            a, b = (1 + 17 * Fraction(x) for x in [l, h])
            assert 0 < a <= b
            if a == b:
                assert not value(c, a)
            else:
                assert value(c, a) * value(c, b) < 0
        data[i] = c
    assert len(data) == 52
    return dict(positive_ray_disks=len(data), roots=roots, coefficients=digest(data))


def run():
    diskmap = Path(__file__).resolve().parents[2] / "cartan/disk_map.json"
    classes = {
        j: d
        for j, d in json.loads(diskmap.read_text())["classes"].items()
        if d["cut"] == "irreducible"
    }
    models = json.loads(Path(__file__).with_name("moving_sign_inputs.json").read_text())
    assert len(classes) == 13 and classes.keys() == models["centroid"].keys()
    V = tri.tri(6)
    ds = {i for d in classes.values() for i in d["disks"]}
    corner = {}
    for k, (n, p) in models["corner"].items():
        assert int(k) in ds
        corner[k] = curves(V[int(k)], n, p, False)
    centroid = {}
    for j, (n, p) in models["centroid"].items():
        d = classes[j]
        i = d["disks"][0]
        T = V[i]
        assert len(d["disks"]) * d["automorphisms"] == 6
        info = curves(T, n, p, True)
        z = [[beta(T, t, e) for e in range(18)] for t in [n, p]]
        assert max(z[0]) < 0 < min(z[1])
        info.update(
            disk=i, automorphisms=d["automorphisms"], beta_sign_numerators=digest(z)
        )
        centroid[j] = info
    return dict(centroid=centroid, corner=corner, slope=slope(V, classes))


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
