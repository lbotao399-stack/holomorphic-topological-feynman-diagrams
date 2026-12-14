"""Physical six-point differences and rank-three-to-five probes for 188 known terms."""

from collections import Counter
from fractions import Fraction as F
from itertools import permutations, combinations
from pathlib import Path
from math import lcm, gcd
import sys, json
from hashlib import sha256
from flint import fmpq_mat, fmpz_mat

BASE = Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six"
sys.path.insert(0, str(BASE / "paired"))
import contacts


def read(name):
    return json.loads((BASE / name).read_bytes())


def terms():
    # The 179 archival source polynomials have two or three pi columns.
    data = {
        i: (order, [(a, b, *map(F, z), *([0] * (6 - len(z)))) for a, b, *z in rows])
        for i, (order, rows) in contacts.tables().items()
    }
    for name in ("bipartite", "unaligned", "aligned"):
        for g, rows in read(name + "/evaluate.json")["polynomial"].items():
            assert int(g) not in data
            new = []
            for a, b, *z in rows:
                col = list(map(F, z))
                # Preserve log and zeta separately until after summing.
                if name == "aligned":
                    col = col + [0, 0, 0]
                else:
                    u, v, x, y, c, *other = col
                    col = [u, v, other[0] if other else 0, x, y, c]
                new.append((a, b, *col))
            data[int(g)] = (range(4), new)
    return data


def br(x, y):
    return x[0] * y[1] - x[1] * y[0]


def momenta(a):
    return ((1, 0), (0, 1), (a, a), (-1 - a, -1 - a))


def labels(test):
    return [tuple(map(int, z)) for z in test.split()]


def trace(test, w, words):
    def loop(word):
        return all(
            test[w[i]][1] == test[w[j]][0] for i, j in zip(word, word[1:] + word[:1])
        )

    return int(all(loop(word) for word in words))


def formula(src, cols):
    a, b, c, _ = src
    x, y, z = br(a, b), br(a, c), br(b, c)
    vals = [(x + y - z) ** 2, (x + y + z) ** 2, (-x + y + z) ** 2]
    out = [0] * 4
    for r in cols:
        U, V, W = vals
        D = -(V**3 - W**3 + 15 * U * (V**2 - W**2) + 15 * U**2 * (V - W))
        assert D % 32 == 0
        out[0] += r * (D // 32)
        out[1] += r * U * (V - W) * (U + V + W)
        out[2] += r * (V - W) * (U * (V + W) + V * W)
        out[3] += r * (U - V) * (V - W) * (W - U)
        vals = vals[1:] + vals[:1]
    return out


def tests():
    both = ("12 21 32 23", "12 32 21 23")
    sep = ("12 23 34 41", "12 34 21 43")
    for n in (3, 4, 5):
        for j, word in enumerate(both if n == 3 else sep):
            for a in (1, 2, 3):
                yield n, labels(word), momenta(a)
            if (n, j) != (3, 1):
                yield n, labels(word), ((1, 0), (0, 1), (1, -2), (-2, 1))


def basis_matrix():
    matrix = []
    for n, p, src in tests():
        cyc = []
        pair = []
        for m in range(1, 4):
            i, j = sorted({1, 2, 3} - {m})
            words = [[0, i, m, j], [0, j, m, i]]
            cyc.append(sum(trace(p, range(4), [word]) for word in words))
            pair.append(trace(p, range(4), [[0, m], [i, j]]))
        single = formula(src, cyc)
        double = formula(src, pair)
        values = [single[k] - n * double[k] for k in range(3)]
        for d in range(2, 7):
            values.extend([n**d * x for x in (double if d % 2 else single)])
        values[6] += 6 * n * double[3]
        matrix.append(values)
    a = fmpz_mat(matrix)
    assert int(a.det()) == -(2**186 * 3**57 * 5**20 * 7**7)
    return a.inv()


def color_values(i, w, labels):
    out = [0] * 7
    for term in contacts.COLORS[i]["bare"]:
        if trace(labels, w, term["trace"]):
            for d, k in term["rank_coefficients"]:
                out[d] += k
    return out


def contract(i, order, rows, inv):
    aut = contacts.GRAPHS[i]["aut"]
    scale = lcm(*(F(x).denominator for _, _, *z in rows for x in z))
    rows = [(a, b, [int(scale * x) for x in z]) for a, b, *z in rows]
    result = [[0] * 6 for j in range(23)]
    derivative = [[0] * 6 for d in range(7)]
    for w in permutations(range(4)):
        # Sign by the parity of the cycle lengths.
        moved = set()
        sign = 1
        for j in w:
            if j not in moved:
                moved.add(j)
                k = w[j]
                while k != j:
                    sign = -sign
                    moved.add(k)
                    k = w[k]

        def evaluate(src):
            a, b, c, d = [src[w[j]] for j in order]
            x, y, z = br(a, b), br(d, c), br(a, c)
            values = [0] * 6
            for h, k, poly in rows:
                v = sign * x ** (6 - h - k) * y**h * z**k
                for j, t in enumerate(poly):
                    values[j] += v * t
            return values

        cache = {}
        for k, (n, mat, src) in enumerate(tests()):
            if src not in cache:
                cache[src] = evaluate(src)
            coeff = sum(t * n**j for j, t in enumerate(color_values(i, w, mat)))
            for j, t in enumerate(cache[src]):
                result[k][j] += coeff * t
        for label, dx, dy in [("12 23 34 41", 1, 0), ("12 21 34 43", 0, -1)]:
            weights = color_values(i, w, labels(label))
            values = [0] * 6
            for h, v in ((1, -45), (2, 9), (3, -1)):
                for s in (1, -1):
                    x, y = s * h * dx, s * h * dy
                    for j, t in enumerate(
                        evaluate(((x, y), (1, 0), (0, 1), (-1 - x, -1 - y)))
                    ):
                        values[j] += v * s * t
            for d, c in enumerate(weights):
                for j, t in enumerate(values):
                    derivative[d][j] += c * t
    recovered = inv * fmpz_mat(result)
    for d in range(7):
        k = 0 if d < 2 else 4 * d - 5
        for j in range(6):
            a = 6 * recovered[k, j] - 12 * (recovered[k + 1, j] + recovered[k + 2, j])
            assert a * 60 * (-1 if d == 1 else 1) == derivative[d][j]
    return recovered / (aut * scale)


def mixed_rank(mixed):
    # At most six independent mixed coordinates. A pencil on six pivot
    # columns suffices because the same elimination expresses all others.
    from sympy import Poly, symbols, interpolate, gcd

    var = symbols("t")
    A, B = ([[m[i, j] for i in range(23)] for m in mixed] for j in (3, 5))
    assert len(A) == 6
    piv = [0, 3, 6, 10, 11, 12]
    T = fmpq_mat(A + B)
    assert T.rank() == fmpq_mat([[r[j] for j in piv] for r in A + B]).rank() == 6
    assert fmpq_mat(A).rank() == fmpq_mat(B).rank() == 5
    assert fmpq_mat([a + b for a, b in zip(A, B)]).rank() == 6

    def pencil(t):
        return fmpq_mat([[a[j] + t * b[j] for j in piv] for a, b in zip(A, B)])

    # The six by six determinant has degree <= 6. Seven zeros suffice.
    assert all(pencil(t).rank() <= 5 for t in range(7))
    minors = []
    for i in range(6):
        for j in range(6):
            values = []
            for t in range(6):
                m = pencil(t)
                v = fmpq_mat(
                    [[m[k, h] for h in range(6) if h != j] for k in range(6) if k != i]
                )
                values.append((t, F(str(v.det()))))
            if any(y for _, y in values):
                minors.append(Poly(interpolate(values, var), var, domain="QQ"))
    g = minors[0]
    for f in minors[1:]:
        g = gcd(g, f)
    roots = [F(175243264, 41170555), F(5257822208, 1301505545)]
    assert g.degree() == 2 and all(g.eval(t) == 0 for t in roots)
    from flint import fmpq

    assert all(pencil(fmpq(t.numerator, t.denominator)).rank() == 4 for t in roots)
    return dict(
        columns=piv, nonzero_minors=len(minors), exceptions=list(map(str, roots))
    )


def pure_rank(labels, graph_rows):
    from flint import nmod_mat

    p = 1000000007

    def residue(x):
        r = F(str(x))
        return r.numerator * pow(r.denominator, -1, p) % p

    pure = []
    ids = []
    top = []
    mixed = []
    for i, r in zip(labels, graph_rows):
        assert all(2 * r[j, 3] + 21 * r[j, 4] == 0 for j in range(23))
        if any(r[j, k] for j in range(23) for k in (3, 5)):
            assert not any(r[j, k] for j in range(19, 23) for k in range(6))
            mixed.append(r)
            continue
        pure.append([residue(r[j, k]) for k in (0, 1, 2) for j in range(23)])
        ids.append(i)
        if any(r[j, k] for j in range(19, 23) for k in range(3)):
            top.append(i)
    assert len(pure) == 182 and len(top) == 10

    def witness(n):
        mat = nmod_mat([row[:n] for row in pure], p)
        pivots = [
            next(k for k, t in enumerate(row) if t)
            for row in mat.transpose().rref()[0].tolist()
            if any(row)
        ]
        assert len(pivots) == n
        det = int(nmod_mat([pure[k][:n] for k in pivots], p).det())
        assert det
        return dict(rows=[ids[k] for k in pivots], det=det)

    return dict(
        prime=p,
        real=witness(23),
        rational=witness(67),
        top=top,
        mixed=mixed_rank(mixed),
    )


def subtraction(total, cert):
    # Reassemble the 4,232 unsolved contributions in the same 23 coordinates.
    bare = read("cartan/resolve.json")["bare_six_loop"]
    original = [
        pair for d in (0, 2, 3, 4, 5, 6) for pair in bare[d][: (3 if d == 0 else 4)]
    ]
    residual = [
        [F(v) - F(str(total[i, j])) for j, v in enumerate(row + [0] * 4)]
        for i, row in enumerate(original)
    ]
    dx = [
        [
            (6 * residual[i][j] - 12 * residual[i + 1][j] - 12 * residual[i + 2][j]) / 6
            for j in range(6)
        ]
        for i in (0, 3, 7, 11, 15, 19)
    ]
    assert all(not any(row[3:]) for row in dx)
    for k, (w, z) in enumerate(((F(-29, 18), F(18, 5)), (F(-1, 36), F(1, 10)), (0, 0))):
        for j in range(3):
            a = (
                dx[1 + 2 * k][j]
                + w * dx[0][j]
                + z * dx[4][j]
                - (dx[2][j] if k == 0 else 0)
            )
            assert -a == F(cert["finite"][k][j])
    return [list(map(str, row)) for row in residual]


def rr(rows, aff=True):
    if not rows:
        return ()
    M, _, r = fmpz_mat(rows).rref()
    out = []
    for a in M.tolist()[:r]:
        g = gcd(*a)
        if next(z for z in a if z) < 0:
            g = -g
        out.append(tuple(int(z) // g for z in a))
    if aff and out and not any(out[-1][:-1]):
        return None
    return tuple(out)


def conditions(values):
    first = Counter()
    second = Counter()
    active = 0
    losses = 0
    for v in values:
        sextic = next((r for r in v if r[6]), None)
        if sextic:
            active += 1
            v = [[x * sextic[6] - y * r[6] for x, y in zip(r, sextic)] for r in v]
        v = rr([[r[i] for i in [0, 3, 5, 2, 4]] for r in v], False)
        losses += int(len(v) == 5 and not sextic)
        group = second if any(r[2] for r in v) else first
        zero = rr(
            [(*u, 0, 0, 0, 0, 0, 0, a) for *u, a, b in v]
            + [(0, 0, 0, *u, 0, 0, 0, b) for *u, a, b in v]
        )
        eqs = []
        for i, j in combinations(range(len(v)), 2):

            def det(a, b):
                return v[i][a] * v[j][b] - v[i][b] * v[j][a]

            eqs.append(
                [det(k, 4) for k in range(3)]
                + [det(3, k) for k in range(3)]
                + [det(k, l) for k, l in combinations(range(3), 2)]
                + [det(3, 4)]
            )
        group[zero] += 1
        group[rr(eqs)] += 1
    assert losses == 235 and active == 38
    return first, second


def search(group, bound, start=()):
    out = Counter()

    def visit(plane, pts, score):
        left = Counter()
        for eq, n in pts.items():
            hit = rr(plane + eq)
            if hit == plane:
                score += n
            elif hit is not None:
                left[hit] += n
        if score >= bound:
            out[plane] = max(out[plane], score)
        if score + sum(left.values()) < bound:
            return
        for term in sorted(left, key=lambda h: len(h) * left[h], reverse=True):
            visit(term, left, score)
            left.pop(term)
            if score + sum(left.values()) < bound:
                break

    visit(start, {k: n for k, n in group.items() if k is not None}, 0)
    return out


def optimize(known, cert):
    # Share only the graphwise upper matrices. The elimination below
    # takes fresh left-kernel combinations before removing dependent rows.
    sys.path.insert(0, str(BASE / "cartan"))
    import shift

    D = shift.residual(known)[0]
    A, B = conditions(D.values())
    assert B[()] == 7
    for t, s in [(1, 27), (2, 12)]:
        out = search(
            Counter({k: n for k, n in B.items() if k and min(2, len(k)) == t}), s
        )
        assert not out
    C = search(A, 90)
    assert len(C) == 177
    good = [(e, n) for e, n in C.items() if search(B, 134 - n, e)]
    ((plane, n),) = good
    assert n == 117
    point = tuple(map(F, cert["proof"]["solution"]))

    def row(j, a):
        return tuple(a.denominator * int(i == j) for i in range(9)) + (-a.numerator,)

    assert plane == tuple(row(j, point[j]) for j in (0, 1, 3, 4, 6))
    x, y = point[:3], point[3:6]
    assert point[6:] == tuple(
        x[i] * y[j] - x[j] * y[i] for i, j in combinations(range(3), 2)
    )
    plane = rr(
        plane + ((0, 0, -1, 0, 0, 58, 0, 36, 0, 0), (0, 0, 0, 0, 0, 1, 0, 0, 1, 0))
    )
    assert search(B, 17, plane) == {tuple(row(j, a) for j, a in enumerate(point)): 17}
    hist = Counter()
    for rows in D.values():
        # Shift matrix scaled by 180. Do not invoke the optimization routines.
        mat = fmpz_mat(
            [
                [
                    180 * r[2] - 290 * r[0] - 180 * r[3] + 648 * r[5],
                    180 * r[4] - 5 * r[0] + 18 * r[5],
                    180 * r[6],
                ]
                for r in rows
            ]
        )
        hist[mat.rank()] += 1
    assert (
        hist == {1: 127, 2: 1135, 3: 31} and sum(i * v for i, v in hist.items()) == 2490
    )
    return dict(
        distinct=[len(A) - 2, len(B) - 2],
        intersections=len(C),
        retained=len(good),
        savings=[n, 17],
        cost=2490,
    )


def check():
    cert = read("cartan/shift.json")
    inv = basis_matrix()
    known = terms()
    assert len(known) == 188
    total = fmpq_mat(23, 6)
    support = Counter()
    digest = sha256()
    per_graph = []
    for i, (order, rows) in sorted(known.items()):
        r = contract(i, order, rows, inv)
        digest.update(str([i] + [str(x) for x in r.entries()]).encode())
        per_graph.append(r)
        total += r
        for j in range(6):
            if any(r[k, j] for k in range(23)):
                support[j] += 1
    soft = []
    for d in range(7):
        k = 0 if d < 2 else 4 * d - 5
        soft.append(
            [
                (6 * total[k, j] - 12 * (total[k + 1, j] + total[k + 2, j]))
                * (-1 if d == 1 else 1)
                for j in range(6)
            ]
        )
    assert all(not any(r[3:]) for r in soft)
    assert [list(map(str, r[:3])) for r in soft] == cert["known_derivatives"]
    return dict(
        optimizer=optimize(known, cert),
        integrated_rank=pure_rank(sorted(known), per_graph),
        residual=subtraction(total, cert),
        known=len(known),
        assignments=24 * len(known),
        centered=24 * len(known) * 12,
        scalar_probes=23 * len(known),
        support=[support[i] for i in range(6)],
        digest=digest.hexdigest(),
        coefficients=[[str(total[i, j]) for j in range(6)] for i in range(23)],
    )


if __name__ == "__main__":
    print(json.dumps(check(), indent=2))
