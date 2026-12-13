"""Independent direct metric-form and sign checks for all even arm depths."""

from pathlib import Path
from itertools import permutations
from math import comb
import json
import sys
from argparse import ArgumentParser

from flint import fmpq as Q, fmpq_mat as Mat

HERE = Path(__file__).resolve().parent
CORE = HERE.parents[1] / "explore/five-d-cs-costello/order-six/six-core"
sys.path[:0] = [str(CORE), str(CORE / "even")]
import single_base as common
import single_mixed_base as mixed


def sign(p):
    return (-1) ** sum(a > b for i, a in enumerate(p) for b in p[i + 1 :])


FOUR = tuple((sign(o), *o) for o in permutations(range(4)))


def geometry(index):
    if index in common.BASES:
        edges, _, C, _ = common.geometry(index)
    else:
        edges, _, C, _ = mixed.geometry(index)
    return edges, Mat(C)


def currents(edges, T, offsets, tails):
    # Solve Kirchhoff on the vertices with 7 grounded.
    D = Mat([[int(v == i) - int(v == j) for i, j in edges] for v in range(2, 7)])
    K = Mat([[Q(i == j) / T[i] for i in range(9)] for j in range(9)])
    flux = D * Mat(offsets)

    def inject(v, w):
        if v != 7:
            for i in range(2):
                flux[v - 2, i] += w[i]

    inject(7, (0, 1))
    for edge, w in tails.items():
        inject(edges[edge][1], w)
    W = K * D.transpose() * (D * K * D.transpose()).solve(flux)
    assert D * W == flux
    return W


def direct(index, x, params):
    z, y, c, d, r, s = map(Q, params)
    same = index in common.BASES
    edges, C = geometry(index)
    T = [*map(Q, (1, 2, 3, 5, 7, 11, 13, 17, x))]
    F = (c, d)
    H = (-c, -1 - d)
    g = 1 if same else 2
    tails = {1: (0, -1)} if same else {1: F, 2: H}
    offsets = [[Q(0), Q(0)] for _ in edges]
    offsets[0] = [z, y]
    for a in range(2):
        offsets[1][a] += r * F[a]
        offsets[g][a] += s * H[a]
    W = currents(edges, T, offsets, tails)
    G = C.transpose() * Mat([[T[i] * C[i, j] for j in range(4)] for i in range(9)])
    U = G.det()
    I = G.inv()
    N = U * (W[0, 0] - z + z * I[0, 0])
    # Direct evaluation of the eight holomorphic forms before any Laplace expansion.
    forms = []
    for a in range(2):
        for i in range(4):
            forms.append(
                [C[j, i] * W[j, a] for j in range(1, 9)]
                + [
                    C[0, i] * (a == 0),
                    C[0, i] * (a == 1),
                    C[1, i] * T[1] * F[a],
                    C[g, i] * T[g] * H[a],
                ]
            )
    assert Mat(forms).rank() == 8
    for j in range(12):
        extra = forms + [[int(i == j) for i in range(12)]]
        if Mat(extra).rank() > len(forms):
            forms = extra
        if len(forms) == 12:
            break
    B = Mat(forms)
    D = B.inv()
    # Work in the last four coordinates in this moving basis.
    dG = [
        C.transpose()
        * Mat([[C[i, j] * D[i - 1, t] if i else 0 for j in range(4)] for i in range(9)])
        for t in range(8, 12)
    ]
    A = Mat(
        [[int(a == 0) * D[8, i + 8] / z - (I * dG[i])[0, a] for i in range(4)] for a in range(4)]
    )
    L = [[p * I * q for q in dG] for p in dG]
    pf = aa = 0
    for eps, i, j, k, l in FOUR:
        p, q = L[i][j], L[k][l]
        pf += eps * (p[0, 1] * q[2, 3] - p[0, 2] * q[1, 3] + p[0, 3] * q[1, 2])
        aa += eps * sum(
            sign((a, b, x, y)) * A[a, i] * A[b, j] * q[x, y]
            for a, b, x, y in permutations(range(4))
            if a < b and x < y
        )
    norm = B.det() * U**3 / ((c if same else -1) * T[1] * T[g])
    return U, N, pf * norm, aa * norm * z * U, A.det() * norm * (z * U) ** 2


DEFAULT = (3, 5, 7, 11, 2, -1)


def evaluate(index, T, params, raw):
    z, y, c, d, r, s = map(Q, params)
    N, a, b, c4 = raw
    if index in common.BASES:
        q = c * (r - s)
        w = z * (d * (r - s) - s) - y * q
    else:
        q = c
        w = z * d - y * c

    def power(poly):
        return Q(poly(*T))

    n = q * sum(power(poly) * r**i * s**j for (i, j), poly in N.items())

    def val(row):
        return sum(
            power(poly) * z**i * q**j * w**k * r**u * s**v for (i, j, k, u, v), poly in row.items()
        )

    return (n, val(a), n * val(a) + 3 * val(b), val(c4))


def at(row, x):
    # Newton interpolation on consecutive integers starting at one.
    out = Q(0)
    pref = Q(1)
    for r in range(len(row)):
        out += row[0] * pref
        pref *= (x - 1 - r) / (r + 1)
        row = [v - u for u, v in zip(row, row[1:])]
    return out


def witness(i, params=DEFAULT):
    table = [direct(i, t, params) for t in range(1, 21)]
    U, N, a, w, c = map(list, zip(*table))
    b = [(s - n * q) / 3 for s, n, q in zip(w, N, a)]
    assert c == [p * q for p, q in zip(N, b)]
    root = 1 - U[0] / (U[1] - U[0])
    assert root < 0
    vals = []
    for row, j in zip([U, N, a, b], [1, 4, 10, 14]):
        assert all(at(row[: j + 1], Q(k + 1)) == row[k] for k in range(j + 1, len(row)))
        vals.append(at(row[: j + 1], root))
    assert vals[0] == vals[3] == 0 and vals[1] * vals[2]
    return dict(T8=str(root), vN=str(vals[1]), a=str(vals[2]), b=str(vals[3]))


def positive(p, sgn):
    assert p and min(int(x) * sgn for x in p.coeffs()) > 0
    return dict(sign=sgn, monomials=len(p), mass=int(sum(p.coeffs())))


def orthant(poly, sgn):
    # r=x/(1+x),s=y/(1+y). Homogenize in each variable to its actual degree.
    R = max(i for i, j in poly)
    S = max(j for i, j in poly)
    out = {}
    for (i, j), p in poly.items():
        for a in range(R - i + 1):
            for b in range(S - j + 1):
                k = (i + a, j + b)
                out[k] = out.get(k, common.ZERO) + p * (comb(R - i, a) * comb(S - j, b))
    result = positive(sum((q for q in out.values()), common.ZERO), sgn)
    result["monomials"] = sum(positive(p, sgn)["monomials"] for p in out.values() if p)
    return result


def signs(i):
    # Import only the raw three four-forms. Reconstruct b and the signs independently.
    from exterior import make

    U, N, sector = make(i)
    a = sector(0)
    same = i in common.BASES

    def product_by_transfer(row):
        result = {}
        for (x, y, w, r, s), p in row.items():
            for (u, v), n in N.items():
                key = (x, y + 1, w, r + u, s + v)
                result[key] = result.get(key, common.ZERO) + n * p
        return {k: p for k, p in result.items() if p}

    seq = sector(2)
    for k, p in product_by_transfer(a).items():
        seq[k] = seq.get(k, common.ZERO) - p
    b = {k: p // 3 for k, p in seq.items() if p}
    assert all(p * 3 == seq[k] for k, p in b.items())
    q4 = sector(4)
    assert product_by_transfer(b) == q4
    assert all(not q % U for q in q4.values())
    assert all((x, y, w) == (1, 2 if same else 3, 0) for x, y, w, r, s in b)
    assert all(x + y + w == (2 if same else 3) and (same or y > 0) for x, y, w, r, s in a)
    samples = [(19, DEFAULT), (23, (2, 3, -5, 7, -2, 3)), (29, (-2, 3, 4, -5, 7, 2))]
    for t, params in samples:
        times = (1, 2, 3, 5, 7, 11, 13, 17, t)
        assert direct(i, t, params) == (U(*times), *evaluate(i, times, params, (N, a, b, q4)))

    def part(row, x, y, w):
        return {(r, s): p for (u, v, t, r, s), p in row.items() if (u, v, t) == (x, y, w)}

    out = {}
    if same:
        n = N[0, 0]

        def entry(x, y, w):
            return a[x, y, w, 0, 0]

        square = entry(0, 0, 2)
        quotient = square // n
        assert n * quotient == square
        out["square_quotient"] = positive(quotient, -1)
        if i == 41:
            c = 2 * entry(1, 1, 0) - entry(1, 0, 1)
            s = entry(0, 0, 2) - entry(0, 1, 1)
            r = b[1, 2, 0, 0, 0]
            assert r == n * (r // n)
            out.update(
                transfer=positive(n, -1),
                center=positive(c, 1),
                stronger_base=positive(c + s, 1),
                addition=positive(r // n, 1),
            )
        return out
    if i != 35:
        out["square"] = orthant(part(a, 0, 1, 2), 1 if i == 25 else -1)
    if i in (25, 35):
        p = part(a, 1, 2, 0)
        q = part(a, 1, 1, 1)
        c = {k: 2 * p.get(k, common.ZERO) - q.get(k, common.ZERO) for k in set(p) | set(q)}
        sgn = -1 if i == 25 else 1
        assert not part(a, 2, 1, 0)
        out.update(
            transfer=orthant(N, 1), center=orthant(c, sgn), addition=orthant(part(b, 1, 3, 0), sgn)
        )
    return out


def reflection(h):
    # Expand the split graph, orient the edges by vertex order and act on
    # a basis of the kernel of the full incidence matrix.
    from flint import fmpz_mat

    extra = [(10 + 2 * j, 11 + 2 * j) for j in range(2 * h - 2)]
    shift = 2 * len(extra)

    def label(v):
        return v + shift if v >= 10 else v

    edges = set()
    for p in common.GRAPHS[54]["chains"]:
        for i, j in zip(p, p[1:]):
            if (i, j) not in ((0, 8), (1, 9)):
                edges.add(tuple(sorted((label(i), label(j)))))
    u, v = 8, 1
    for x, y in extra:
        for e in ((u, x), (x, y), (y, v)):
            edges.add(tuple(sorted(e)))
        u, v = x, y
    edges.add((0, u))
    edges.add(tuple(sorted((v, 9))))
    edges = sorted(edges)
    n = 14 + shift
    m = len(edges)
    assert m == 6 * h + 13
    swap = list(range(n))
    for i, j in [(0, 9), (1, 8), (2, 7), (3, 6), *extra]:
        swap[i], swap[j] = j, i
    assert swap[-4:] == list(range(n - 4, n))
    change = [(swap[i], swap[j]) for i, j in edges]
    perm = [edges.index(tuple(sorted(e))) for e in change]
    S = Mat(
        [[int(i == p) * (1 if a < b else -1) for p, (a, b) in zip(perm, change)] for i in range(m)]
    )
    B = fmpz_mat([[int(x == v) - int(y == v) for x, y in edges] for v in range(n)])
    null, r = B.nullspace()
    assert r == 2 * h + 4
    C = Mat([[null[i, j] for j in range(r)] for i in range(m)])
    D = C.transpose() * C
    X = D.solve(C.transpose() * S * C)
    assert C * X == S * C
    assert X.det() * sign(perm) == -1
    return [m, r, sign(perm), int(X.det())]


def rank(h):
    source = {}
    if h == 1:
        for name in ("single", "single_mixed"):
            rows = json.loads((CORE / (name + ".json")).read_text())
            source.update({int(i): x["polynomial"] for i, x in rows.items()})
    else:
        rows = json.loads((CORE / "even/eight.json").read_text())
        source = {int(i): u for row in rows.values() for i, u in row["rows"].items()}
    assert set(source) == set(range(11, 55))
    assert [i for i, row in source.items() if not row] == [54]
    # Evaluation on a unisolvent six-point set, independent of coefficient ordering.
    values = {}
    for i, row in sorted(source.items()):
        assert all(x >= h + 1 and x + y <= h + 3 for x, y, *_ in row)
        values[i] = [
            sum((c ** (x - h - 1) * d**y * Q(pair[j]) for x, y, *pair in row), Q(0))
            for c, d in ((0, 0), (1, 0), (2, 0), (0, 1), (0, 2), (1, 1))
            for j in (0, 1)
        ]

    def basis(ids):
        rows = []
        selected = []
        for i in ids:
            A = Mat(rows + [values[i]])
            if A.rank() > len(rows):
                rows.append(values[i])
                selected.append(i)
        return selected

    for i, j in {**common.SPLIT, **mixed.SPLIT}.items():
        for c, d in ((1, 0), (2, 0), (3, 0), (1, 1), (1, 2), (2, 1)):

            def value(label, x, y, r):
                return sum(Q(pair[r]) * x**u * y**v for u, v, *pair in source[label])

            for r in range(2):
                assert value(i, c, d, r) - value(i, -c, c + d, r) + 3 * value(j, c, d, r) == 0
    common_ids = set(common.BASES + tuple(common.SPLIT.values()))
    one = basis(sorted(common_ids))
    two = basis(sorted(set(source) - common_ids))
    assert len(one) == 6 and len(two) == 12
    det = Mat([values[i] for i in two]).det()
    return dict(nonzero=43, common_rows=one, mixed_rows=two, mixed_determinant=str(det))


def run():
    selected = (14, 24, 25, 32, 35, 37, 41)
    data = dict(
        reflections=[reflection(h) for h in range(1, 9)],
        ranks={str(h): rank(h) for h in (1, 2)},
        poles={str(i): witness(i) for i in sorted(common.BASES + mixed.BASES)},
        signs={},
    )
    for i in selected:
        data["signs"][str(i)] = signs(i)
        print("sign check", i, flush=True)
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    path = Path(__file__).with_suffix(".json")
    text = json.dumps(result, indent=2) + "\n"
    if args.write:
        path.write_text(text)
    elif path.read_text() != text:
        raise ArithmeticError("Even-arm review changed.")
    print("22 exact denominator witnesses, 7 sign tables, 2 rank checks passed")
