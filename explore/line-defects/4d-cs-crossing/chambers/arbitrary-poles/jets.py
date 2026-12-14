"""Order-four sign and unordered Wilson moments, with arbitrary spoke jets."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import factorial, prod, isqrt
from pathlib import Path
import json, sys
from flint import fmpz_mpoly_ctx

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
import resistance as R
import gaussian

# A row of the unfactored two-root polynomial is indexed by
# (power of the first source, degree in the first and second split).
INDEX = [(a, i, j) for a in (0, 1, 2) for i in range(a + 1) for j in range(3 - a)]


def shapes():
    for triples, rows in gaussian.shapes().items():
        g = gaussian.GaussianLink(triples)
        if g.adjacent or g.parallel:
            continue
        h, order = R.reanchor(g)
        yield rows[0][0], h, order


def pairs(g):
    return [()] if g.l == 3 else list(combinations(range(4), 2))


def multiply(v, w):
    data = defaultdict(int)
    for (a, i, j), u in v.items():
        for (b, k, h), f in w.items():
            data[a + b, i + k, j + h] += u * f
    return dict(data)


class Piece:
    def __init__(self, g, values=None):
        self.g = g
        edges, deleted, ix = R.simplify(g)
        self.edges, self.deleted, self.ix = edges, deleted, ix
        l, n = g.l, len(edges)
        assert l in (3, 4) and 0 not in deleted and ix[0] == 0
        self.symbolic = values is None
        self.a = a = (
            fmpz_mpoly_ctx.get(tuple("abcdefghi"[:n])).gens()
            if values is None
            else tuple(values)
        )
        assert len(a) == n
        if not self.symbolic:
            assert all(int(x) == x > 0 for x in a)
        grounded = [(max(l - 1, u), max(l - 1, v)) for u, v in edges]
        self.X = R.Metric(edges, a)
        self.Y = Y = R.Metric(grounded, a)
        self.jac = a[ix[deleted[0]]] * a[ix[deleted[1]]]
        self.current = []
        for k in deleted:
            left, right = grounded[ix[k]]
            p0 = Y.current(left, l - 1)
            p1 = Y.current(right, l - 1)
            self.current.append([(x, y - x) for x, y in zip(p0, p1)])
        self.currents = [
            {(1, 0, 0): x, (1, 1, 0): y, (0, 0, 0): z, (0, 0, 1): w}
            for (x, y), (z, w) in zip(*self.current)
        ]
        self.spokes = []
        for e in range(l):
            u, v = edges[ix[e]]
            assert e in (u, v)
            f = 1 if e == u else -1
            raw = {k: f * b for k, b in self.currents[ix[e]].items()}
            if e in deleted:
                h = deleted.index(e)
                raw[1 - h, 0, 0] -= Y.d if f == 1 else 0
                raw[1 - h, 1 - h, h] += f * Y.d
            self.spokes.append(raw)
        K = Y.k
        partial = defaultdict(int)
        jump = prod(
            1 if g.edges[k][0] == g.l + v else -1
            for k, v in zip(deleted, (g.xroot, g.yroot))
        )
        if g.choices is None:
            g.choices = list(g.exterior())
        for W, B, C, d in g.choices:
            if not all(i in B for i in deleted):
                continue
            b, c = sorted(ix[e] for e in B if e not in deleted)
            i, j, k, h = sorted(ix[e] for e in C)
            weight = K[i][j] * K[k][h] + K[i][k] * K[j][h] + K[i][h] * K[j][k]
            partial[tuple(ix[e] for e in W), b, c] += d * jump * weight
        self.partial = partial

    def base(self, pair):
        X = self.X
        if not pair:
            H = X.d
        else:
            i, j = pair
            f = X.current(j, i)
            H = sum(a * b * c for a, b, c in zip(self.a, f, R.path(self.edges, j, i)))
        entries = defaultdict(int)
        for (W, b, c), co in self.partial.items():
            co *= f[W[0]] if pair else X.k[W[0]][W[1]]
            entries[b, c] += co
        out = defaultdict(int)
        for (b, c), co in entries.items():
            for z, u in multiply(self.currents[b], self.currents[c]).items():
                out[z] += co * u
        assert set(out).issubset(INDEX)
        for z, co in out.items():
            if self.symbolic:
                assert not co % self.a[0]
                out[z] = co / self.a[0]
            else:
                out[z] = F(co, self.a[0])
        return H, dict(out)

    def dress(self, base, jets):
        assert len(jets) == self.g.l
        poly = base
        for row, j in zip(self.spokes, jets):
            assert j >= 0
            for _ in range(j):
                poly = multiply(poly, row)
        return poly

    def moment(self, dressed, jets, p, point=None):
        """Numerator before division by pi^3 X sqrt(H) Y^(11/2+J)."""
        g = self.g
        J = sum(jets)
        q = 4 + J - p
        assert min(p, q) > 0
        scale = F(
            g.flag * (-1) ** (1 + J) * factorial(p) * factorial(q),
            2 ** (g.v + 1 + int(g.l == 3)),
        )
        if self.symbolic:
            ring = self.a[0].context()
            from flint import fmpq_mpoly_ctx

            RQ = fmpq_mpoly_ctx.get(ring.names())

            def apply(f, v):
                return RQ.from_dict(f.to_dict()) * v.numerator / v.denominator

        else:

            def apply(f, v):
                return f * v

        total = 0
        for (power, i, j), coef in dressed.items():
            if power != p - 1:
                continue
            w = (
                F(1, (1 + i) * (1 + j))
                if point is None
                else F(point[0]) ** i * F(point[1]) ** j
            )
            total += apply(coef * self.jac, w * scale)
        return total

    def original(self, point, jets, p):
        """Full Gaussian comparison with the same split per reduced edge."""
        assert not self.symbolic
        g = self.g
        raw = [F(self.a[i]) for i in self.ix]
        for k, t in zip(self.deleted, point):
            u, v = self.edges[self.ix[k]]
            for j, i in enumerate(self.ix):
                if i == self.ix[k]:
                    raw[j] *= t if u in g.edges[j] else 1 - t
        state = g.at([1 / t for t in raw], jets=jets, p=p)

        def evaluate(pair, H):
            ((b, s),) = state.power({pair: F(1)})
            y = self.Y.d
            z = s * y * H
            root = F(isqrt(z.numerator), isqrt(z.denominator))
            assert root**2 == z
            return (
                b * root * self.X.d * y ** (5 + sum(jets)) * self.jac / prod(raw) ** 2
            )

        return evaluate


# These are algebraic evaluations on Y=0, never heat assignments.
# The paired indices are in the reference order AFTER reanchoring.
SPECIAL = {
    168: {
        (0, 1): (-13311, 39060, 33480, 33480, 50220, 16740, 16740, 50220),
        (0, 3): (64272, 53560, 32136, 10712, 26780, -26256, 26780, 21424),
        (1, 2): (242508, 222299, 161672, 222299, 141463, -152220, 242508, 141463),
        (1, 3): (916, 6412, 10992, 916, 2748, 3664, 1832, -3525),
        (2, 3): (13392, -17028, 20088, 20088, 15624, 2232, 6696, 11160),
    },
    228: {
        (0, 1): (-13311, 39060, 33480, 33480, 50220, 16740, 16740, 50220),
        (0, 2): (136917, 136917, 24894, 99576, 149364, 112023, -79200, 74682),
        (1, 2): (-1215, -4455, 3851, 2835, 3645, -3240, -810, -405),
        (1, 3): (6928, 38104, -27384, 17320, 31176, 38104, 13856, 17320),
        (2, 3): (38335, 61336, 69003, 76670, 30668, 30668, -29310, 69003),
    },
}
RESONANCE = {
    (168, (1, 3)): (916, 6412, 10992, 916, 2748, 3664, 1832, -3525),
    (228, (1, 2)): (-828, -460, 1012, -2110, 92, -828, 644, -92),
}
SPECIAL_CLASS = {168: 168, 204: 168, 228: 228, 240: 228}


def sign(data):
    data = list(data)
    assert any(data) and (min(data) >= 0 or max(data) <= 0), data
    return 1 if max(data) > 0 else -1


def bernstein(poly, r, s):
    """Convert a polynomial on the unit square from ordinary powers."""
    from math import comb

    assert all(i <= r and j <= s for i, j in poly)
    return [
        sum(
            c * F(comb(k, i) * comb(l, j), comb(r, i) * comb(s, j))
            for (i, j), c in poly.items()
            if i <= k and j <= l
        )
        for k in range(r + 1)
        for l in range(s + 1)
    ]


def signed_currents(w, point):
    assert all(point) and not w.Y.d(*point)
    rows = [{k: int(f(*point)) for k, f in row.items()} for row in w.spokes]
    out = []
    for row in rows:
        a, b, c, d = [row[k] for k in ((1, 0, 0), (1, 1, 0), (0, 0, 0), (0, 0, 1))]
        assert sign([a, a + b]) == sign([c, c + d])
        out.append(sign([a, a + b]))
        # Every current numerator is proportional to the first as a polynomial.
        i = next(k for k in rows[0] if rows[0][k])
        assert all(row[j] * rows[0][i] == row[i] * rows[0][j] for j in rows[0])
    return rows, out


def ordinary(w, base):
    """One exact cancellation on every jet and test split."""
    Y = w.Y.d
    assert all(not f % Y for f in base.values())
    q = {k: f / Y for k, f in base.items()}
    for j in range(8):
        other = tuple(a**2 + j * a + 1 for a in range(2, len(w.a) + 1))
        constant = int(Y(0, *other))
        slope = int(Y(1, *other)) - constant
        assert slope > 0 and constant > 0
        point = (-constant,) + tuple(slope * z for z in other)
        check = {k: int(f(*point)) for k, f in q.items()}
        if not any(check.values()):
            continue
        rows, _ = signed_currents(w, point)
        sq = multiply(rows[0], rows[0])
        i = next(i for i in check if check[i])
        assert sq[i] and all(check.get(k, 0) * sq[i] == sq[k] * check[i] for k in sq)
        return [j, str(F(check[i], sq[i]))]
    raise AssertionError("no pole witness")


def special(w, index, pair, base):
    """One missing extreme split and a possible third cancellation."""
    Y = w.Y.d
    first = int(index in (168, 240))
    r = 2 * first
    cls = SPECIAL_CLASS[index]
    assert {j for (j, k, l), f in base.items() if f} == {1, r}
    assert all(not f % (Y**2) for f in base.values())

    def extract(deg):
        return {(i, j): f / (Y**2) for (a, i, j), f in base.items() if a == deg}

    A, B = extract(r), extract(1)
    point = SPECIAL[cls][pair]
    signed_currents(w, point)

    def test(data, h, k, p):
        return sign(bernstein({z: int(f(*p)) for z, f in data.items()}, h, k))

    sa = test(A, r, 2 - r, point)
    sb = test(B, 1, 1, point)
    key = (cls, pair)
    if key not in RESONANCE:
        assert sa == sb
        return [sa, sb]
    assert sa == -sb
    point = RESONANCE[key]
    _, signs = signed_currents(w, point)
    third = []
    for row, sg in zip(w.spokes, signs):
        extra = defaultdict(int)
        for (d, k, l), f in row.items():
            data = B if d == first else A
            for (i, j), g in data.items():
                extra[i + k, j + l] += (1 if d == first else 2) * f * g
        assert all(not t % Y for t in extra.values())
        third.append(
            sg * test({k: f / Y for k, f in extra.items()}, first + 1, 2 - first, point)
        )
    assert len(set(third)) == 1
    return [sa, sb, third[0]]


def rules(n):
    """Open nodes and exact interpolatory weights through degree n-1."""
    nodes = [F(j, n + 1) for j in range(1, n + 1)]
    out = []
    for a in nodes:
        v = [F(1)]
        for b in nodes:
            if b == a:
                continue
            v = [(x - b * y) / (a - b) for x, y in zip([F(0)] + v, v + [F(0)])]
        out.append((a, sum(x / (j + 1) for j, x in enumerate(v))))
    assert all(sum(w * a**j for a, w in out) == F(1, j + 1) for j in range(n))
    return out


def compare(g, stencil):
    n = len(g.edges) - 2
    vals = tuple(1 + i + i * i for i in range(n))
    w = Piece(g, vals)
    signed = {pair: w.base(pair) for pair in pairs(g)}
    evaluations = 0
    for jets, p in stencil:
        q = 4 + sum(jets) - p
        targets = {
            pair: w.moment(w.dress(b, jets), jets, p) for pair, (H, b) in signed.items()
        }
        for (u, i), (v, j) in product(rules(p), rules(q)):
            orig = w.original((u, v), jets, p)
            for pair, (H, b) in signed.items():
                targets[pair] -= i * j * orig(pair, H)
                evaluations += 1
        assert not any(targets.values()), targets
    return evaluations


def check():
    table = json.loads((HERE.parent / "resistance.json").read_text())
    keys = {tuple(map(tuple, row["edges"])): j for j, row in enumerate(table)}
    result = []
    counts = Counter()
    controls = 0
    for index, g, order in shapes():
        n = g.l
        stencil = [([0] * n, 2), ([1] * n, 3), ([2, 0, 2] + [0] * (n - 3), 4)]
        controls += compare(g, stencil)
        w = Piece(g)
        for pair in pairs(g):
            H, b = w.base(pair)
            key, _ = R.canonical(w.edges, g.l, pair)
            k = keys[key]
            counts[k] += 1
            assert (not any(b.values())) == (k == 0)
            if not k:
                cert = []
            elif index in SPECIAL_CLASS:
                cert = special(w, index, pair, b)
            else:
                cert = ordinary(w, b)
            result.append([index, order, pair, k, cert])
    assert [counts[j] for j in range(7)] == [4, 16, 4, 32, 16, 23, 7]
    assert Counter(len(r[-1]) for r in result) == Counter({0: 4, 2: 94, 3: 4})
    return dict(
        gaussian_checks=controls, counts=[counts[j] for j in range(7)], rows=result
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
