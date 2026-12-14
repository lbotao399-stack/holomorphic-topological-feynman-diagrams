"""Independent half-angle and Laurent-polynomial audit of the unaligned prism."""

from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, factorial, prod
from pathlib import Path
from fractions import Fraction
from hashlib import sha256
import json
from flint import fmpq as Q, fmpq_mat as Mat, fmpq_poly as Poly

HERE = (
    Path(__file__).resolve().parents[2]
    / "explore/five-d-cs-costello/order-six/unaligned"
)


def nonzero(row):
    return tuple((k, v) for k, v in row.items() if v)


def add(row, times, terms):
    for k, v in terms:
        row[k] += times * v


def letter(z, j):
    # Coefficient of u^j after differentiating with u d/du, u=tan(theta/2).
    if z == "x":
        return 2 * (-1) ** (j // 2) * (j % 2)
    if z == "s":
        return int(j == 0)
    if z == "l":
        return int(j == 0) + 2 * (-1) ** (j // 2) * (j > 0 and not j % 2)
    if z == "c":
        return 2 * (j % 2)
    assert z == "t"
    return 4 * (j % 4 == 2)


@cache
def taylor(w, n):
    if not w:
        return Q(n == 0)
    if not n:
        assert not letter(w[-1], 0)
        return Q(0)
    return sum(letter(w[0], j) * taylor(w[1:], n - j) for j in range(n + 1)) / n


@cache
def constant(A, i, w):
    # Constant Laurent coefficient of sin(theta)^(-A) cos(theta)^i times J(w).
    assert A >= 0 and i >= 0
    v = Q(0)
    for j in range(1 + A // 2):
        for k in range(1 + min(i, A // 2 - j)):
            c = comb(A - i, j) if A >= i else (-1) ** j * comb(i - A + j - 1, j)
            v += (-1) ** k * comb(i, k) * c * taylor(w, A - 2 * j - 2 * k)
    return v / 2**A


@cache
def decomposition(a):
    # Reduce forms s^(-a) v^k dtheta, v=cos(theta), by linear algebra.
    low = -14 if a == 0 else -1
    high = 40
    basis = []
    labels = []
    for j in range(low + 1, high):
        if j == 0 and a % 2:
            continue
        basis.append({j - 1: -j, j + 1: j + 1 - a})
        labels.append(j)
    extra = (
        [("s", 0, a - 1), ("l", 1, a - 1), ("t", -1, a + 1)]
        if a % 2
        else [("x", 0, a), ("c", -1, a)]
    )
    for z, k, d in extra:
        basis.append(
            {k + 2 * i: (-1) ** i * comb(d // 2, i) for i in range(d // 2 + 1)}
        )
        labels.append(z)
    mat = Mat([[p.get(j, 0) for j in range(low, high + 1)] for p in basis])
    inv = mat.inv()
    return {
        k: tuple(
            (label, inv[k - low, i])
            for i, label in enumerate(labels)
            if inv[k - low, i]
        )
        for k in range(low, high + 1)
    }


@cache
def inner(h, r, d):
    # The primitive for one Mellin pole in powers of cos(theta).
    row = Counter()
    poly = Counter()
    if d == 1:
        t = (h - 1) // 2
        for i in range(t + 1):
            poly[r - 1 + 2 * i] += 2 * (-1) ** i * comb(t, i)
    else:
        assert d == 2
        for (w, i), v in inner(h, r, 1):
            if w:
                row["t" + w, 0] += 2 * v
            else:
                poly[i - 1] += 2 * v
                poly[i + 1] -= 2 * v
    for k, v in nonzero(poly):
        for t, c in decomposition(0)[k]:
            if isinstance(t, str):
                row[t, 0] += c * v
            else:
                row["", t] += c * v
    return nonzero(row)


@cache
def upper(a, k, w):
    assert k >= -1
    row = Counter()
    for i, c in decomposition(a)[k]:
        if isinstance(i, str):
            row[i + w] += c
            continue
        if not i:
            row[w] += c
        row[""] -= c * constant(a - 1, i, w)
        if w:
            delta, j = {"x": (0, 0), "c": (0, -1), "t": (1, -1)}[w[0]]
            add(row, -c, upper(a - 1 - delta, i + j, w[1:]))
    return nonzero(row)


@cache
def merge(a, b):
    # All choices of positions for the letters of the first word.
    row = Counter()
    for k in combinations(range(len(a) + len(b)), len(a)):
        u, v = iter(a), iter(b)
        row[
            "".join(next(u) if j in k else next(v) for j in range(len(a) + len(b)))
        ] += 1
    return nonzero(row)


@cache
def primitive(h, r, d, q, e):
    row = Counter()
    for (w, i), c in inner(h, r, d):
        for (v, j), t in inner(h, q, e):
            a = 23 - int(not w) - int(not v)
            k = 12 - h - r - q + i + j
            for word, m in merge(w, v):
                for k0 in (k, k + 2):
                    add(row, 2 * m * c * t, upper(a, k0, word))
    return nonzero(row)


@cache
def partial(nodes):
    # Interpolate rational residues at off-pole values, with no derivatives.
    poles = Counter(nodes)
    assert max(poles.values()) <= 2
    col = [(j, i) for j, a in poles.items() for i in range(1, a + 1)]
    test = range(max(nodes) + 1, max(nodes) + len(nodes) + 1)
    M = Mat([[Q(2, k - j) ** i for j, i in col] for k in test])
    y = Mat([[prod(Q(2, k - j) for j in nodes)] for k in test])
    x = M.solve(y)
    return tuple((j, i, x[t, 0]) for t, (j, i) in enumerate(col) if x[t, 0])


@cache
def gamma(k):
    if k < 0:
        return 2 * gamma(k + 2) / k
    assert k >= 1
    return Q(1) if k <= 2 else Q(k - 2, 2) * gamma(k - 2)


def mixed(p):
    d, a, f, c, b, _, _, x, y, z, *_, m = p
    rim = [a, 13 - x, 13 - m, f]
    spokes = [d, c + x + y - 13, 13 - y, b]
    h = 13 - f
    u = v = 0
    left, right = [], []
    for i, l in enumerate(rim):
        u += 13 - spokes[i] - rim[i - 1]
        v += 13 - spokes[i] - l
        if i < 3:
            for j in range((13 - l) // 2):
                # (f-l+u+v)/2 = v since v-u=f-l.
                left.append(v - 2 * j)
                right.append(-u - 2 * j)
    assert u == v == 0
    assert max(0, *left) + max(0, *right) < f
    assert h + len(left) + len(right) > 13
    row = Counter()
    for r, i, A in partial(tuple(sorted(left))):
        for q, j, B in partial(tuple(sorted(right))):
            add(row, A * B, primitive(h, r, i, q, j))
    a0 = row.pop("", Q(0))
    a2 = row.pop("xx", Q(0))
    a3 = row.pop("lcc", Q(0))
    a4 = row.pop("sxtc", Q(0))
    b2 = row.pop("tc", Q(0))
    row["cc"] += b2
    row["lxx"] += a3
    row["xtx"] -= a3 / 2
    row["sctx"] -= a4
    row["stcx"] -= 2 * a4
    row["stxc"] -= 2 * a4
    assert not nonzero(row), (p, row)
    scale = (
        gamma(13) * prod(gamma(13 - k) / gamma(k) for k in [a, f, y, z]) / gamma(h) ** 2
    )
    return tuple(scale * r for r in (a0, a2 / 8 - b2 / 24, 21 * a3 / 16, -a3 / 8, a4))


def angle_test():
    # The two lower-end radii 1/2,1/3 have complementary doubled arctangents.
    n = 196

    @cache
    def piece(w, d):
        return sum(taylor(w, j) / d**j for j in range(n + 1))

    def period(w):
        return sum(
            piece(w[:j][::-1].translate(str.maketrans("sctl", "cslt")), 3)
            * piece(w[j:], 2)
            for j in range(len(w) + 1)
        )

    K = period("sxtc") + period("sctx") + 2 * period("stcx") + 2 * period("stxc")
    # A nonempty series has all coefficients bounded by 4^length.
    margin = Q(6 * 5 * 4 * 4**4, 2**n)
    low, high = K - margin, K + margin
    assert int(low * 10**48) == int(high * 10**48)
    return low, high


def double_shuffle():
    from itertools import product

    def alphabet(n):
        return [
            "".join(w)
            for w in product("z0123", repeat=n)
            if w[0] != "0" and w[-1] != "z"
        ]

    def colors(w):
        # A digit is the sum modulo four of the harmonic colors read so far.
        p = -1
        root = 0
        row = []
        for j, z in enumerate(w):
            if z != "z":
                row.append((j - p, (int(z) - root) % 4))
                p, root = j, int(z)
        return row

    def generator(A, B):
        length = len(A) + len(B)
        w = Counter()
        for S in combinations(range(length), len(A)):
            a, b = iter(A), iter(B)
            w["".join(next(a) if j in S else next(b) for j in range(length))] += 1
        U, V = colors(A), colors(B)
        for k in range(max(len(U), len(V)), len(U) + len(V) + 1):
            for S in combinations(range(k), len(U)):
                for T in combinations(range(k), len(V)):
                    if len(set(S) | set(T)) < k:
                        continue
                    exponents = [0] * k
                    phase = [0] * k
                    for pos, seq in [(S, U), (T, V)]:
                        for j, (d, r) in zip(pos, seq):
                            exponents[j] += d
                            phase[j] += r
                    term = "".join(
                        "z" * (d - 1) + str(sum(phase[: i + 1]) % 4)
                        for i, d in enumerate(exponents)
                    )
                    w[term] -= 1
        return w

    conj = str.maketrans("13", "31")
    basis = [w for w in alphabet(4) if w < w.translate(conj)]

    def imag(r):
        assert all((w[0] != "0" and w[-1] != "z") or not v for w, v in r.items())
        return [r[w] - r[w.translate(conj)] for w in basis]

    M = []
    for i in (1, 2):
        for A in alphabet(i):
            for B in alphabet(4 - i):
                if i == 1 or A <= B:
                    M.append(imag(generator(A, B)))
    for w in alphabet(3):
        M.append(imag(generator("0", w)))
    # x = -i (L_1-L_3), c = L_0-L_2, s = L_z, t = L_0+L_2-L_1-L_3.
    factors = dict(
        x={"1": 1, "3": -1},
        c={"0": 1, "2": -1},
        s={"z": 1},
        t={"0": 1, "1": -1, "2": 1, "3": -1},
    )
    test = Counter()
    # J(xx)J(sx)=3J(sxxx)+2J(xsxx)+J(xxsx) by shuffling.
    for w, c in {
        "sxtc": 3,
        "sctx": 3,
        "stxc": 6,
        "stcx": 6,
        "sssx": -6,
        "sxxx": 6,
        "xsxx": 4,
        "xxsx": 2,
    }.items():
        for s in product(*(factors[i] for i in w)):
            test["".join(s)] += c * prod(factors[i][j] for i, j in zip(w, s))
    goal = imag(test)
    # Produce and verify an actual rational linear combination.
    pivots = {}
    for row, vec in enumerate(M + [goal]):
        v = {k: Q(c) for k, c in enumerate(vec) if c}
        coeff = {row: Q(-1)}
        while v:
            i = min(v)
            a = v[i]
            if i not in pivots:
                assert row < len(M)
                pivots[i] = [{k: y / a for k, y in d.items()} for d in [v, coeff]]
                break
            for u, w in zip((v, coeff), pivots[i]):
                for k, y in w.items():
                    u[k] = u.get(k, 0) - a * y
                    if not u[k]:
                        del u[k]
    assert coeff.pop(len(M)) == -1
    assert all(
        sum(c * M[i][j] for i, c in coeff.items()) == x for j, x in enumerate(goal)
    )
    return dict(
        rows=len(M),
        cols=len(goal),
        rank=len(pivots),
        target=[[i, str(c)] for i, c in sorted(coeff.items())],
    )


@cache
def angular(nodes):
    t = Poly([0, 1])
    assert len(nodes) >= 7
    g = prod(t - Q(x, 2) for x in nodes)

    # Angular rational function. Sum left residues by inverting the
    # opposite polynomial in the quotient by the left one.
    def point(s):
        b, u, v = g.xgcd((-1) ** len(nodes) * g(t - s))
        assert b == 1
        val = (v % g)[len(nodes) - 1]
        return (
            val
            * 2
            * s
            * prod(s * s - Q(j * j, 4) for j in range(1, 11, 2))
            / factorial(11)
        )

    bounds = Counter()
    m = Counter(nodes)
    for x, u in m.items():
        for y, v in m.items():
            if x < y:
                continue
            order = u + v - 1 - int(x == y or x - y in (1, 3, 5, 7, 9))
            bounds[x - y] = max(bounds[x - y], order)
    cols = [
        (j, k)
        for j in sorted(bounds)
        for k in range(1, bounds[j] + 1)
        if j or k % 2 == 0
    ]

    def basis(s, j, k):
        if not j:
            return s ** (-k)
        return (s - Q(j, 2)) ** (-k) + (-s - Q(j, 2)) ** (-k)

    pts = [Q(i + 10) for i in range(len(cols) + 2)]
    assert max(nodes) < 2 * pts[0]
    M = Mat([[basis(s, j, k) for j, k in cols] for s in pts])
    b = Mat([[point(s)] for s in pts])
    L = len(cols)
    sol = Mat([[M[i, j] for j in range(L)] for i in range(L)]).solve(
        Mat([[b[i, 0]] for i in range(L)])
    )
    assert M * sol == b
    val = [Q(0)] * 3
    for i, (x, k) in enumerate(cols):
        a = sol[i, 0]
        if a == 0:
            continue
        if x >= 11:
            assert x % 2 == 0
        for node in ([x, -x] if x else [0]):
            v = a * ((-1) ** k if node < 0 else 1)
            start = 11 - node
            first = 1 + (node % 2)
            for j in range(min(start, first), max(start, first), 2):
                val[0] -= (1 if start > first else -1) * v * Q(2, j) ** k
            if k % 2 == 0:
                assert k <= 4
                val[k // 2] += (
                    v * (1 if node % 2 else 2**k - 1) * Q(1, 6 if k == 2 else 90)
                )
    return tuple(val)


def ring(rim, hub):
    n = len(rim)
    for mask in range(1, 2**n - 1):
        S = {i for i in range(n) if mask >> i & 1}
        inside = sum(hub[i] for i in S) + sum(rim[i] for i in S if (i + 1) % n in S)
        assert inside < 13 * len(S)
    nodes = []
    shift = 0
    factor = gamma(13)
    for i, x in enumerate(rim):
        assert x % 2 and x <= 11
        shift += 13 - hub[i] - (rim[i - 1] + x) // 2
        d = (11 - x) // 2
        factor *= factorial(d) / gamma(x)
        nodes.extend(range(shift - d, shift + d + 1, 2))
    assert not shift
    pts = tuple(sorted(x - min(nodes) for x in nodes))
    key = min(pts, tuple(pts[-1] - k for k in pts[::-1]))
    return tuple(a * factor for a in angular(key))


V = tuple(range(6))
E = (
    list(combinations(range(4), 2))
    + [(j, i) for i in (4, 5) for j in range(i) if j < 4]
    + [(4, 5)]
)
idx = {r: i for i, e in enumerate(E) for r in (e, e[::-1])}
triples = [[idx[e] for e in combinations(t, 2)] for t in combinations(V, 3)]


def complete(t, j):
    t = t[:]
    for i in V:
        if i != j:
            t[idx[i, j]] = 26 - sum(t[idx[i, k]] for k in V if k != i and k != j)
    assert sum(t) == 78 and max(t) < 13
    assert max(t[i] + t[k] + t[l] for i, k, l in triples) < 26
    return tuple(t)


def terminal(p):
    if not all(p[i] for i in (2, 3, 8, 9)):
        return "star", p
    if p[14] == 0:
        return "m0", p
    if p[0] == 0:
        return "d0", p
    if p[6] == 0:
        return "mixed", p
    if p[7] == 0:
        return "mixed", tuple(
            p[i] for i in (0, 4, 3, 2, 1, 5, 7, 6, 9, 8, 11, 10, 13, 12, 14)
        )
    return "", p


def parse():
    steps = {}
    leaves = {}
    for line in (HERE / "route.txt").read_text().splitlines():
        vals = [int(c, 18) - 5 for c in line[:-3]]
        p = tuple(vals[:15])
        b = vals[15:]
        x, y, j = map(int, line[-3:])
        assert len({x, y, j}) == 3
        assert complete(b, j) == tuple(b)
        # Suppress infinity j; twice the divergence at the finite x.
        q = Counter({tuple(b): 26 - 2 * b[idx[x, y]]})
        for i in set(V) - {x, y, j}:
            d = b[idx[x, i]]
            if d:
                q[tuple(b)] -= d
                for r, k in ((x, -1), (i, 1)):
                    t = b[:]
                    t[idx[x, i]] += 2
                    t[idx[y, r]] -= 2
                    q[complete(t, j)] += k * d
        pivot = q.pop(p)
        assert pivot and p not in steps and terminal(p)[0] == ""
        steps[p] = []
        for v, a in nonzero(q):
            label, rep = terminal(v)
            if label:
                leaves[rep] = label
            else:
                assert rep in steps and rep != p
            steps[p].append((rep, Q(-a, pivot)))
    return leaves, steps


def odd_period(p, kind):
    powers = list(p)

    def at(i, j):
        return powers[idx[i, j]]

    scale = Q(1)
    if kind == "star":
        i = next(i for i in (3, 2) if sum(bool(at(i, j)) for j in V if j != i) == 3)
        rest = tuple(k for k in V if k != i)
        nbr = [u for u in rest if at(i, u)]
        assert all(0 < at(i, u) < 13 for u in nbr)
        for a in nbr:
            x = at(i, a)
            scale *= gamma(13 - x) / gamma(x)
            powers[idx[tuple(b for b in nbr if b != a)]] += 13 - x
        order = next(
            t
            for t in combinations(rest, 3)
            if all(at(a, b) % 2 for a, b in combinations(t, 2))
        )
        center = next(u for u in rest if u not in order)
    else:
        # Alternative gauge. Use the opposite end of the wheel as origin.
        if kind == "m0":
            seq = [(4, 3, 1)]
        else:
            seq = [(0, 2, 5), (2, 0, 4)]

            def possible(t, c, u, v):
                return (
                    all(t[idx[c, k]] > 0 for k in (u, v))
                    and sum(t[idx[c, k]] > 0 for k in V if k != c) == 4
                )

            if not possible(p, *seq[0]) or at(2, 5) + at(0, 2) + at(0, 5) <= 13:
                seq = [(1, 2, 4), (3, 0, 4)]
        shift = 0
        for i, x, y in seq:
            assert sum(bool(at(k, i)) for k in V if k != i) == 4, (p, seq, i, powers)
            z, t = sorted(k for k in V if k != i and k != x and k != y and at(k, i))
            assert all(0 < at(i, k) < 13 for k in (x, y, z, t))
            for a, b in [(x, y), (z, t)]:
                delta = at(i, a) + at(i, b) - 13
                powers[idx[a, b]] += delta
                for k in (a, b):
                    old = at(i, k)
                    powers[idx[i, k]] -= delta
                    scale *= gamma(at(i, k)) / gamma(old)
                    shift += at(i, k) % 2 - old % 2
            assert complete(powers, 5) == tuple(powers)
        assert shift == 4
        absent = [e for i, e in enumerate(E) if powers[i] == 0]
        order = next(
            (a, c, b, d)
            for (a, b), (c, d) in combinations(absent, 2)
            if len({a, b, c, d}) == 4
            and all(at(i, j) % 2 for i in (a, b) for j in (c, d))
        )
        center = next(i for i in V[::-1] if i not in order)
    rim = [at(i, j) for i, j in zip(order, order[1:] + order[:1])]
    hub = [at(i, center) for i in order]
    vals = ring(rim, hub)
    if kind == "star":
        assert vals[0] == 0
        a, b = vals[1:]
    else:
        assert vals[2] == 0
        a, b = vals[:2]
    return (scale * a, scale * b, Q(0), Q(0), Q(0))


def phase():
    leaves, steps = parse()
    expected = {
        tuple(p): tuple(map(Q, v))
        for p, v in map(json.loads, (HERE / "one.jsonl").read_text().splitlines())
    }
    assert set(expected) == {p for p, k in leaves.items() if k == "mixed"}
    values = {}
    for p, k in sorted(leaves.items()):
        if k == "mixed":
            row = mixed(p)
            assert row == expected[p]
        else:
            row = odd_period(p, k)
        values[p] = row
    digests = {}
    for k in ("m0", "d0"):
        data = [[p, list(map(str, v[:2]))] for p, v in values.items() if leaves[p] == k]
        digests[k] = sha256(
            json.dumps(data, separators=(",", ":")).encode()
        ).hexdigest()
        assert digests[k] == json.loads((HERE / "mzero.json").read_text())[k]["sha256"]
    h = sha256()
    for p, v in values.items():
        if leaves[p] == "star":
            h.update(
                (str(p) + str(tuple(Fraction(str(c)) for c in v[:3])) + "\n").encode()
            )
    digests["star"] = h.hexdigest()
    assert digests["star"] == json.loads((HERE / "star.json").read_text())["sha256"]
    for p, rhs in steps.items():
        values[p] = tuple(sum(a * values[v][j] for v, a in rhs) for j in range(5))
    orig = json.loads((HERE.parent / "six-core/two.json").read_text())["286"]
    archived = {
        tuple(p): tuple(map(Q, v))
        for p, v in map(json.loads, (HERE / "periods.jsonl").read_text().splitlines())
    }
    val = Mat([[Q(0)] * 5 for _ in range(22)])
    tested = []
    for q, *entries in orig["rows"]:
        a, b, c, d, e, f, g, h, i = q
        p = complete([d, a, f, c, b, 0, g, h, i, e] + [0] * 5, 5)
        assert p in steps
        r = tuple(x * prod(gamma(z) for z in q) / gamma(13) for x in values[p])
        assert r == archived[tuple(q)], (p, r, archived[tuple(q)])
        tested.append(r)
        val += Mat([[Q(x)] for l in entries for x in l]) * Mat([list(r)])
    assert len(tested) == len(archived)
    obj = json.loads((HERE / "evaluate.json").read_text())
    for i in range(18):
        m, n = orig["basis"][i % 6]
        poly = obj["polynomial"][str(286 + i // 6)]
        v = next(([Q(x) for x in z] for a, b, *z in poly if (a, b) == (m, n)), [0] * 5)
        assert all(v[j] == val[i, j] for j in range(5))
    for i in range(18, 22):
        v = obj["original_divided_by_64"][str(2 * (i - 18))]
        assert all(Q(v[j]) * 64 == val[i, j] for j in range(5))
    for k, path in [
        ("shifted_increment", "paired-extra/shift.json"),
        ("paired_divided_by_two", "paired/contacts.json"),
    ]:
        rows = json.loads((HERE.parent / path).read_text())["mixed"]["286"]
        for d, row in obj[k].items():
            if int(d) % 2:
                continue
            for i, target in enumerate(row):
                assert Q(target) == sum(
                    Q(dict(weights).get(int(d), 0)) * archived[tuple(q)][i]
                    for q, weights in rows
                )
    return dict(
        digests=digests,
        bounds=checker(tested, obj),
        steps=len(steps),
        leaves=Counter(leaves.values()),
        periods=len(tested),
        scalar_rank=Mat([list(r) for r in tested]).rank(),
        source_columns=val.nrows(),
        source_rank=Mat([[val[i, j] for j in range(5)] for i in range(18)]).rank(),
        nodes=angular.cache_info().misses,
        beta_products=primitive.cache_info().misses,
        partials=partial.cache_info().misses,
    )


def constants():
    # Bounds independent of the assembled detector intervals.
    n = 192

    def atan(q):
        return sum(Q((-1) ** j, (2 * j + 1) * q ** (2 * j + 1)) for j in range(n))

    pi = 16 * atan(5) - 4 * atan(239)
    log2 = sum(Q(2, (2 * j + 1) * 3 ** (2 * j + 1)) for j in range(n))

    def alt(d, spacing):
        a = [Q(1, (1 + spacing * j) ** d) for j in range(n)]
        s = Q(0)
        for i in range(n):
            s += a[0] / 2 ** (i + 1)
            a = [x - y for x, y in zip(a, a[1:])]
        return s

    zeta = alt(3, 1) * 4 / 3
    b2 = alt(2, 2)
    b4 = alt(4, 2)
    K = 4 * b4 + pi**2 * b2 / 6
    lo, hi = angle_test()
    eps = Q(100, 2**n)
    assert lo < K - eps < K + eps < hi
    return [Q(1), pi**2, zeta, pi**2 * log2, K], eps


def checker(values, expected):
    base, eps = constants()

    def lower(row):
        return sum(v * c - abs(v) * eps for v, c in zip(row, base))

    assert all(2 * x + 21 * y == 0 for _, _, x, y, _ in values)
    least = min(lower(row) for row in values)
    assert least > 0
    signs = {}
    for key in ["original_divided_by_64", "shifted_increment"]:
        d = {}
        for n, s in expected[key].items():
            row = list(map(Q, s))
            if not any(row):
                sign = 0
            elif lower(row) > 0:
                sign = 1
            else:
                assert lower([-v for v in row]) > 0
                sign = -1
            d[n] = sign
        signs[key] = d
    signs["least_positive_lower_times_10^24"] = int(least * 10**24)
    signs["K_times_10^48_floor"] = int(base[-1] * 10**48)
    return signs


if __name__ == "__main__":
    print(
        json.dumps(
            dict(periods=phase(), shuffle=double_shuffle()), indent=2, sort_keys=True
        )
    )
