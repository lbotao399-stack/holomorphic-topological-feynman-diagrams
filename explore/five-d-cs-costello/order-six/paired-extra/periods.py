"""Exact four-position integrals on the unresolved paired stream."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import cache
from hashlib import sha256
from itertools import combinations
from math import lcm, prod
from pathlib import Path
import json
from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
GRAPHS = json.loads((PARENT / "census/graphs_10.json").read_text())
LABELS = [
    line
    for line in map(json.loads, (HERE / "smaller.jsonl").read_text().splitlines())
    if line[0] not in (59, 286, 383)
]
IDX = range(15)
FREE = range(14)
FOUR = list(combinations(FREE, 4))
M = [(i, j) for i in range(5) for j in range(5 - i)]


def parity(a):
    return (-1) ** sum(i > j for i, j in combinations(a, 2))


def incidence(edges, n):
    return fmpz_mat(
        [[int(u == a) - int(u == b) for u in range(n - 1)] for a, b in edges]
    )


def adjugate(A):
    d = int(A.det())
    B = (d * A.inv()).tolist()
    C = fmpz_mat([[int(q) for q in row] for row in B])
    assert A * C == fmpz_mat(
        [[d * int(i == j) for j in range(len(B))] for i in range(len(B))]
    )
    return d, C


def chains(i):
    return GRAPHS[i]["chains"]


def endpoints(i):
    return tuple((p[0], p[-1]) for p in chains(i))


def moments(pair, other):
    # Corresponding marks are triples (core edge, source slot, input label).
    common = [
        (i, j, p[1] < q[1])
        for i, p in enumerate(pair)
        for j, q in enumerate(other)
        if p[0] == q[0]
    ]
    return coupling(tuple(common))


@cache
def coupling(common):
    rows = []
    for a in M:
        row = []
        for b in M:
            d = prod(j + 1 for j in a + b)
            for i, j, first in common:
                d //= a[i] + 1 if first else b[j] + 1
                d *= a[i] + b[j] + 2
            row.append(d)
        rows.append(row)
    den = lcm(*(z for row in rows for z in row))
    C = [[den // z for z in row] for row in rows]
    # Use one representative per proportional row.
    groups = defaultdict(list)
    for i, row in enumerate(C):
        groups[tuple(Q(x, row[0]) for x in row)].append((i, row[0]))
    scale = lcm(*(x.denominator for r in groups for x in r))
    return den * scale, tuple(
        (tuple(g), tuple((i, int(scale * x)) for i, x in enumerate(row)))
        for row, g in groups.items()
    )


def multiply(forms):
    # (a+b*s+c*t) factors in the two positions of one coordinate.
    poly = {(0, 0): 1}
    for a, b, c in forms:
        h = defaultdict(int)
        for (i, j), v in poly.items():
            h[i, j] += v * a
            h[i + 1, j] += v * b
            h[i, j + 1] += v * c
        poly = h
    return tuple(poly[t] for t in M)


def haf(C, K):
    if not K:
        return 1
    return sum(C[K[0]][K[i]] * haf(C, K[1:i] + K[i + 1 :]) for i in range(1, len(K)))


class Core:
    def __init__(self, edges, R=None):
        assert len(edges) == 15
        self.edges = edges
        self.R = R or (1,) * 15
        assert self.R[-1] == 1
        self.P = {}
        B = incidence(edges, 10)
        # Take the nullspace of B^T, saturating with a greedy tree.
        tree = []
        for e in IDX:
            candidate = fmpz_mat([B.tolist()[i] for i in tree + [e]])
            if candidate.rank() > len(tree):
                tree.append(e)
        chords = [i for i in IDX if i not in tree]
        treeB = fmpz_mat([B.tolist()[i] for i in tree])
        assert abs(treeB.det()) == 1
        invT = treeB.inv().transpose().tolist()
        route = [[0] * 9 for j in IDX]
        for i, e in enumerate(tree):
            route[e] = list(map(int, invT[i]))
        route = fmpz_mat(route)
        C = []
        for i in chords:
            delta = fmpz_mat([[int(j == i)] for j in IDX])
            C.append(
                list(
                    map(
                        int,
                        (delta - route * B.transpose() * delta).transpose().tolist()[0],
                    )
                )
            )
        self.C = C
        Cmat = fmpz_mat(C)
        assert not any(x for r in (Cmat * B).tolist() for x in r)
        D = fmpz_mat([[self.R[i] * int(i == j) for i in IDX] for j in IDX])
        U, adj = adjugate(Cmat * D * Cmat.transpose())
        self.U = U
        J = Cmat.transpose() * adj * Cmat
        A = fmpz_mat([[U * int(i == j) for i in IDX] for j in IDX]) - J * D
        assert not any(x for r in (Cmat * D * A).tolist() for x in r)
        assert B.transpose() * A == U * B.transpose()
        self.route = [list(map(int, row)) + [0] for row in (A * route).tolist()]
        self.J = [list(map(int, r)) for r in J.tolist()]
        self.A = [list(map(int, r)) for r in A.tolist()]
        # Integer Wick weights after extracting -1/(8 U^3).
        self.det = {}
        self.wick = {}
        for K in combinations(IDX, 6):
            val = int(fmpz_mat([[r[k] for k in K] for r in C]).det())
            assert abs(val) <= 1
            if val:
                self.det[K] = val
                if K[-1] < 14:
                    w = val * haf(self.J, K)
                    if w:
                        self.wick[K] = w
        assert U == sum(prod(self.R[e] for e in K) for K in self.det)
        self.table = defaultdict(list)
        for K, w in self.wick.items():
            rem = [i for i in FREE if i not in K]
            for I in combinations(rem, 4):
                L = tuple(i for i in rem if i not in I)
                self.table[I].append((L, w * parity(K + I + L)))

    def signed_orientation(self, i):
        p = chains(i)
        B = incidence([e for path in p for e in zip(path, path[1:])], 14)
        C = [[j for j, path in zip(row, p) for _ in path[1:]] for row in self.C]
        d = fmpz_mat(B.transpose().tolist() + C).det()
        assert abs(d) == sum(prod(len(p[e]) - 1 for e in K) for K in self.det)
        return (1 if d > 0 else -1) * (-1) ** sum(
            (14 - e) * (len(path) - 2) for e, path in enumerate(p)
        )

    def polys(self, pair):
        i, j = [t[0] for t in pair]
        assert i < j
        key = (i, j)
        if key not in self.P:
            # A simultaneous sign reversal is immaterial in four factors.
            v = self.edges[i][1]
            u = self.edges[j][1]
            forms = [
                (self.route[e][v] - self.route[e][u], self.A[e][i], -self.A[e][j])
                for e in FREE
            ]
            pol = {}
            for I in FOUR:
                slots = I + key
                det = self.det.get(tuple(sorted(slots)), 0)
                if det:
                    r = multiply(forms[k] for k in I)
                    if any(r):
                        sign = det * parity(slots)
                        pol[I] = tuple(sign * x for x in r)
            self.P[key] = pol
        return self.P[key]

    def integrate(self, i, w, orientation):
        p = chains(i)
        marks = [(e, j - 10, w[j - 10]) for e, path in enumerate(p) for j in path[1:-1]]
        assert [m[1] for m in marks] == list(range(4))
        x, y = ([m for m in marks if m[2] // 2 == k] for k in range(2))
        Lx, Ly = self.polys(x), self.polys(y)
        den, couplings = moments(x, y)
        # Y is transformed once per support; Wick weights are shared across all positions.
        tot = 0
        for a, b in couplings:
            Y = {J: sum(q[j] * c for j, c in b) for J, q in Ly.items()}
            for I, p in Lx.items():
                X = sum(p[i] * c for i, c in a)
                if X:
                    tot += X * sum(
                        w * t for J, w in self.table.get(I, ()) if (t := Y.get(J))
                    )
        sign = orientation * parity([a[1] for a in x + y])
        # Restore U^(15/2) to give the homogeneous degree-30 polynomial.
        return Q(
            -sign * tot * prod(self.R[e] for e, _, _ in marks), 8 * den * self.U**6
        )


def finite():
    # Restore the three previously integrated mixed blocks, from unshifted trace data.
    A = json.loads((HERE / "shift.json").read_text())["finite"]

    def extend(a):
        r = list(map(Q, a))
        if len(r) == 3:
            return r[:2] + [Q(0)] * 3 + r[2:]
        if len(r) == 5:
            return r + [Q(0)]
        assert len(r) == 6
        return r

    F = {int(k): extend(v) for k, v in A.items()}
    for folder in ("aligned", "unaligned", "bipartite"):
        data = json.loads((PARENT / folder / "evaluate.json").read_text())
        rows = {int(k): extend(v) for k, v in data["paired_divided_by_two"].items()}
        for k in (2, 4, 6):
            row = rows[k].copy()
            if k == 2:
                for j, m in [(0, Q(13, 6)), (3, 1), (5, 20)]:
                    row = [x - m * y for x, y in zip(row, rows[j], strict=True)]
            assert row == extend(data["shifted_increment"][str(k)])
            F[k] = [x + y for x, y in zip(F[k], row, strict=True)]
            key = (
                "shifted_finite_with_pi4_last"
                if folder == "unaligned"
                else "shifted_finite"
            )
            assert F[k] == extend(data[key][str(k)])
    return {k: list(map(str, v)) for k, v in F.items()}


def census():
    from sys import stderr

    groups = defaultdict(list)
    profiles = Counter()
    for i, w, q in LABELS:
        groups[GRAPHS[i]["core"]].append((i, w, q))
        profiles[tuple(sorted(len(c) - 2 for c in chains(i) if len(c) > 2))] += 1
    assert (
        len(groups) == 25
        and len(LABELS) == 8971
        and len(set(i for i, w, q in LABELS)) == 3966
    )
    report = {}
    signs = Counter()
    weights = Counter()
    for g, L in sorted(groups.items()):
        c = Core(endpoints(L[0][0]))
        s = {i: c.signed_orientation(i) for i in sorted(set(a for a, _, _ in L))}
        active = Counter()
        vals = []
        S = Counter()
        for i, w, q in L:
            assert c.edges == endpoints(i)
            z = c.integrate(i, w, s[i])
            signs[(z > 0) - (z < 0)] += 1
            vals.append((i, w, str(z)))
            for j, f in q:
                weights[j] += 1
                active[j] += 1
                S[j] += Q(f) * z
        report[g] = dict(
            U=c.U,
            labels=len(L),
            graphs=len(s),
            columns=[active[j] for j in (2, 4, 6)],
            weighted=[str(S[j]) for j in (2, 4, 6)],
            first=vals[:2],
            sha256=sha256(json.dumps(vals).encode()).hexdigest(),
        )
        print(g, len(vals), report[g]["weighted"], file=stderr, flush=True)
    return dict(
        finite=finite(),
        profiles=sorted(profiles.items()),
        signs=sorted(signs.items()),
        weights=sorted(weights.items()),
        cores=report,
    )


if __name__ == "__main__":
    print(json.dumps(census(), indent=2))
