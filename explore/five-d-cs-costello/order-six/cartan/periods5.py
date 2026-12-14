"""Two surviving angle coefficients on the rank-six term of marked core one."""

import json, subprocess, sys
from functools import cache
from itertools import product, combinations
from math import comb, prod, isqrt
from pathlib import Path
from tempfile import TemporaryDirectory
from hashlib import sha256

from flint import fmpq as Q, nmod_mat, nmod_poly, fmpz_mat, fmpz
import networkx as nx
from networkx.algorithms.isomorphism import GraphMatcher
import fold, fractions5, soft
from tripod import odd
from four_lengths import pencil
from poles import GRID
from soft import parity

here = Path(__file__).resolve().parent
pmod = 1000001633
T0 = list(range(1, 12)) + [16]


def field(q):
    q = Q(q)
    return int(q.p) * pow(int(q.q), -1, pmod) % pmod


@cache
def rule(mark):
    roots = (
        [921122511, 641585470, 358416164, 78879123],
        [861044112, 829802589, 170199045, 138957522],
    )[mark]

    def moment(k):
        if not mark:
            return Q(1, k + 1)
        return (
            Q(2, 2 * k + 3)
            + Q(2, 3) * prod(Q(2 * i, 2 * i + 3) for i in range(1, k + 1))
            - Q(1, k + 1)
        )

    M = nmod_mat([[pow(x, i, pmod) for x in roots] for i in range(8)], pmod)
    R = nmod_mat([[field(moment(i))] for i in range(8)], pmod)
    w = nmod_mat(M.tolist()[:4], pmod).solve(nmod_mat(R.tolist()[:4], pmod))
    assert M * w == R
    return list(zip(roots, map(int, w.entries())))


def combos(r, rep, h):

    C, _, labels, begin, sign = fractions5.paths(r, rep, h)
    a, _, _ = r["terms"][0]["flags"]
    A = [(1 if a > 0 else -1) * row[abs(a) - 1] for row in r["cycles"]]

    @cache
    def det(k):
        if len(set(k)) < 5:
            return 0
        return int(fmpz_mat([C[i] for i in k]).det())

    marks = sorted(labels, key=labels.get)
    choices = [s for s in combinations(range(10), 5) if 7 in s and 8 not in s]
    slots = range(11)
    pairs = []
    for four in combinations(slots, 4):
        coef = int(fmpz_mat([A] + [C[e] for e in four]).det())
        if not coef:
            continue
        free = [e for e in slots if e not in four]
        used = free + marks
        for subset in choices:
            other = tuple(x for x in range(10) if x not in subset)
            n = (
                (
                    -parity(subset + other)
                    * det(tuple(used[t] for t in subset))
                    * det(tuple(used[t] for t in other))
                )
                * coef
                * parity(list(four) + free)
            )
            if n:
                pairs.append(
                    (
                        n,
                        four,
                        [2 * e + int(t not in subset) for t, e in enumerate(free)],
                    )
                )
    return pairs, C, labels, begin, sign


def rows(path):
    raw = Path(path).read_bytes()
    assert (
        sha256(raw).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    five = [r for line in raw.splitlines() if isinstance((r := json.loads(line)), dict)]
    reps, groups = fold.marked_groups(five)
    k = 1
    assert len(groups[k]) == 17
    rep = reps[k]
    graph = nx.Graph(rep)
    pair = [j for j, e in enumerate(rep) if 5 in e and 0 not in e]
    chosen = [0, 1, 2, *pair]
    symmetries = sorted(
        (
            tuple(rep.index(tuple(sorted([w[a], w[b]]))) for a, b in rep),
            tuple(w[j] for j in range(8)),
        )
        for w in GraphMatcher(graph, graph).isomorphisms_iter()
    )
    assert chosen == [0, 1, 2, 7, 10]
    for r, _, initial, _, edge, _ in groups[k]:
        perm, w = next((perm, w) for perm, w in symmetries if perm[edge] not in chosen)
        h = {v: w[i] for v, i in initial.items()}
        (term,) = r["terms"]
        _, _, labels, _, _ = fractions5.paths(r, rep, h)
        l = labels[perm[edge]]
        p = soft.mom[l]
        br = [
            soft.bracket([3 * s + t for s, t in zip(x, z)], p)
            for x, y, z in term["vectors"]
        ]
        if not br[2]:
            continue
        yield r, rep, h, perm[edge], l, br[2]


def serialize(r, rep, h, edge, l, br):
    pairs, C, labels, begin, sign = combos(r, rep, h)
    (term,) = r["terms"]
    factor = Q(-sign * br * isqrt(T0[edge]), 16 * term["signed_denominator"])
    assert edge in (8, 11) and isqrt(T0[edge]) ** 2 == T0[edge]
    out = [field(factor), len(pairs)]
    for v, f, m in pairs:
        out.extend([v % pmod, *f, *m])
    out.extend(sorted(labels, key=labels.get))
    out.extend(z % pmod for row in C for z in row)
    for nodes in product(*(rule(i == l) for i in range(3))):
        out.append(prod(w for z, w in nodes) % pmod)
        for j, row in enumerate(begin):
            for d in range(2):
                q = labels.get(j)
                out.append(
                    (row[d] - (0 if q is None else soft.mom[q][d] * nodes[q][0])) % pmod
                )
    return " ".join(map(str, out))


def pencils(rep):
    cots = []
    for cut in combinations(range(12), 5):
        if nx.is_tree(nx.Graph([e for j, e in enumerate(rep) if j not in cut])):
            cots.append((sum(1 << j for j in cut), prod(T0[j] for j in cut)))

    def coeff(y):
        return pencil(
            [(s, w // 11 * y if (s >> 10) & 1 else w) for s, w in cots], (0, 1, 2), 7
        )

    Z, W = coeff(0), coeff(1)
    return [[Z[0][j], W[0][j] - Z[0][j], Z[1][j], W[1][j] - Z[1][j]] for j in range(5)]


def data(pencils):
    for x, y in product(range(1, 8), repeat=2):
        A, C, *B = [u + v * y + x * (w + z * y) for u, v, w, z in pencils]
        assert A * C == B[0] * B[1] + B[1] * B[2] + B[2] * B[0]
        for m in GRID:
            t = [e + 1 for e in m]
            T = T0[:]
            T[:3] = t
            T[7], T[10] = x, y
            U = (
                C
                + sum((sum(B) - b) * r for b, r in zip(B, t))
                + A * (t[0] * t[1] + t[1] * t[2] + t[0] * t[2])
            )
            assert U % pmod
            yield [U % pmod, *T]


def evaluate(path, cachepath=None):
    networks = list(rows(path))
    assert fmpz(pmod).is_prime()
    assert [r["terms"][0]["j"] for r, *_ in networks] == [97, 106]
    pencils0 = pencils(networks[0][1])
    points = list(data(pencils0))
    prefix = (here.parent / "color-spans/values.cpp").read_text().split("using Row")[0]
    source = (
        "#include <vector>\n"
        + prefix.replace("1000000007", str(pmod))
        + (here / "periods5.cpp").read_text()
    )
    payload = (
        "\n".join(
            [serialize(*r) for r in networks] + [" ".join(map(str, w)) for w in points]
        )
        + "\n"
    )
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "eval"
        subprocess.run(
            ["g++", "-O3", "-std=c++17", "-o", str(exe), "-x", "c++", "-"],
            input=source.encode(),
            check=True,
        )
        raw = subprocess.check_output([str(exe)], input=payload.encode())
    if cachepath:
        Path(cachepath).write_bytes(raw)
    cols = [list(map(int, line.split())) for line in raw.splitlines()]
    assert len(cols) == len(points)
    for idx in [0, len(cols) // 2, len(cols) - 1]:
        U, *T = points[idx]
        for i, (r, rep, h, *_) in enumerate(networks):
            vals, det = fold.point(r, rep, h, list(map(Q, T)))
            assert field(det) == U and field(det**7 * vals[2]) == cols[idx][i]
    return pencils0, cols, sha256(raw).hexdigest()


def recover(cols):
    # Three incident powers on a lower set, then ordinary tensor interpolation.
    M = nmod_mat(
        [[prod((1 + i) ** j for i, j in zip(m, k)) % pmod for k in GRID] for m in GRID],
        pmod,
    )
    N = nmod_mat([[pow(i, j, pmod) for j in range(7)] for i in range(1, 8)], pmod)
    inv = N.inv()
    out = []
    for column in zip(*cols):
        vals = nmod_mat(49, 259, list(column), pmod)
        mat = M.solve(vals.transpose())
        out.append([])
        samples = mat.tolist()
        for i, m in enumerate(GRID):
            poly = inv * nmod_mat(7, 7, samples[i], pmod) * inv.transpose()
            out[-1].append([nmod_poly(row, pmod) for row in poly.tolist()])
    return out


@cache
def beta(k):
    u = 6 - k[1]
    v = 6 - k[2]
    return field(
        4
        * odd(2 * u - 1)
        * odd(2 * v - 1)
        * odd(11 - 2 * u - 2 * v)
        / ((12 - sum(k)) * odd(13))
    )


@cache
def weights(m):
    n = sum(m)
    power = [1]
    for i in range(1, 12):
        power.append(power[-1] * (11 - 2 * n - 2 * i) * pow(2 * i, -1, pmod) % pmod)
    ans = []
    for r, s in product(range(m[1] + 1), range(m[2] + 1)):
        d = 11 - n + r + s
        coeff = sum(
            (-1) ** (r + s + m[0] - j) * comb(m[0], j) * beta((j, m[1] - r, m[2] - s))
            for j in range(m[0] + 1)
        )
        coeff = coeff * comb(m[1], r) * comb(m[2], s) % pmod
        if coeff:
            ans.append((d, r, s, coeff))
    return power, ans


def sample(Y, pencils, polys):
    V = pencils[0][2]
    A, C, B1, B2, B3 = [
        nmod_poly([(u + v * Y) % pmod, (w + z * Y) % pmod], pmod) / V
        for u, v, w, z in pencils
    ]
    lam = int(B1[1])
    x0 = -B1[0] / B1[1]
    assert B1(x0) == 0
    X = nmod_poly([x0, 1], pmod)
    r2 = int(A(x0))
    assert r2 and A(X) == nmod_poly([r2, 1], pmod)
    U, W = B2(X), B3(X)
    factors = [[U**i * W**j for j in range(7)] for i in range(7)]
    sums = [0, 0]
    for j, m in enumerate(GRID):
        power, parts = weights(m)
        vals = [nmod_poly([int(t(Y)) for t in block[j]], pmod)(X) for block in polys]
        a = [power[i] * pow(r2, 5 - sum(m) - i, pmod) % pmod for i in range(12)]
        for d, r, s, coeff in parts:
            f = factors[r][s]
            mult = coeff * pow(lam, -d, pmod) % pmod
            for ix, v in enumerate(vals):
                b = f * v
                sums[ix] += mult * sum(int(b[i]) * a[d - i] for i in range(d + 1))
    return [z % pmod for z in sums]


def params(pencils):
    V = pencils[0][2]

    def shift(row):
        u, v, w, z = row
        assert z == 0
        return Q(pencils[0][0] * w - u * V, V * (w - v))

    a, b, c = shift(pencils[4]), shift(pencils[3]), Q(pencils[2][2], V)
    assert len(set(map(field, (a, b, c)))) == 3
    x = nmod_poly([0, 1], pmod)
    u, v, w, z = pencils[2]
    assert z == V and w == V * c
    assert (pencils[0][0] + V * x) * (w + z * x) - V * (u + v * x) == V * V * (
        x + field(a)
    ) * (x + field(b))
    return a, b, c


def reduce_coeff(F, shifts):
    P = prod(nmod_poly([a, 1], pmod) for a in shifts)
    D = prod(nmod_poly([a, 1], pmod) ** n for a, n in zip(shifts, (17, 17, 22)))
    assert F.degree() <= 67
    # Solve all 68 rational coefficients together after clearing D.
    mat = []

    def poly(x):
        assert x.degree() <= 67
        mat.append([int(x[i]) for i in range(68)])

    X = nmod_poly([0, 1], pmod)
    for a, n in zip(shifts, (17, 17, 22)):
        ax = X + a
        for j in range(1, n + 1):
            poly((D // (ax**j)) * (P.derivative() / 2 - j * (P // ax)))
    for j in range(10):
        g = X**j
        poly(D * (P * g.derivative() + P.derivative() * g / 2))
    poly(D)
    poly(D // (X + shifts[0]))
    M = nmod_mat(mat, pmod).transpose()
    b = nmod_mat([[int(F[i])] for i in range(68)], pmod)
    sol = M.solve(b)
    assert M * sol == b
    # Pole orders for F/D.
    rem = F
    orders = []
    for a, n in zip(shifts, (17, 17, 22)):
        while n and not rem(-a):
            rem = rem // (X + a)
            n -= 1
        orders.append(n)
    return [int(sol[i, 0]) for i in (66, 67)], orders


def replay(pencils, cols, sha):
    polys = recover(cols)
    abc = params(pencils)
    shifts = list(map(field, abc))
    points = list(range(1, 73))
    vals = []
    for y in points:
        row = sample(y, pencils, polys)
        D = prod(pow(y + a, n, pmod) for a, n in zip(shifts, (17, 17, 22))) % pmod
        assert D
        vals.append([e * D % pmod for e in row])
    E = nmod_mat([[pow(y, i, pmod) for i in range(68)] for y in points], pmod)
    U = nmod_mat(E.tolist()[:68], pmod).solve(nmod_mat(vals[:68], pmod))
    assert E * U == nmod_mat(vals, pmod)
    a, b = [nmod_poly(w, pmod) for w in U.transpose().tolist()]
    rows = [reduce_coeff(g, shifts) for g in (a, b, a + b)]
    matrix = nmod_mat([r[0] for r in rows[:2]], pmod)
    assert matrix.det() and all(rows[2][0])
    return dict(
        modulus=pmod,
        pencils=pencils,
        shifts=list(map(str, abc)),
        placements=[97, 106],
        settings=len(cols),
        stream=sha,
        controls=len(points) - 68,
        coefficients=[r[0] for r in rows],
        poles=[r[1] for r in rows],
        degrees=[g.degree() for g in (a, b, a + b)],
        determinant=int(matrix.det()),
    )


if __name__ == "__main__":
    print(json.dumps(replay(*evaluate(sys.argv[1])), indent=2))
