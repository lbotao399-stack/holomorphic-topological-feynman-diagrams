"""Specialization-safe ranks at neutral relative spin six over Q[z]."""

from collections import Counter, defaultdict
from pathlib import Path
from math import comb
import runpy, json
from flint import fmpq_poly as P, fmpq, fmpq_mat

lift = runpy.run_path(
    str(Path(__file__).resolve().parents[3] / "notes/reviews/2026-12-13-d4lift.py")
)
add, word = lift["add"], lift["word"]
basis = lift["basis"]()
z = P([0, 1])


def diag(matrix):
    # Unimodular row and column operations only. No Smith divisibility needed.
    A = [dict(row) for row in matrix if row]
    factors = []
    while A:
        count = Counter(j for row in A for j in row)
        _, _, i, j = min(
            (v.degree(), (count[j] - 1) * (len(row) - 1), i, j)
            for i, row in enumerate(A)
            for j, v in row.items()
        )
        while True:
            pivot = A[i][j]
            for k, row in enumerate(A):
                if k == i or j not in row:
                    continue
                scale, remainder = divmod(row[j], pivot)
                for h, v in A[i].items():
                    add(row, h, -scale * v)
                if remainder:
                    i = k
                    break
            else:
                # Now other entries in column j are zero. Column operations
                # subtracting multiples of j affect this row alone.
                for k, v in list(A[i].items()):
                    if k == j:
                        continue
                    r = v % pivot
                    if r:
                        A[i][k] = r
                        j = k
                        break
                    del A[i][k]
                else:
                    factors.append(pivot / pivot.leading_coefficient())
                    del A[i]
                    break
        A = [row for row in A if row]
    return factors


def level(m, q):
    # Set level one and eliminate each contractible pair B_j,Q(B_j).
    out = {}
    for a, v in lift["classical"](m, q).items():
        assert a[-1][0] == 5 and a[-1][1] > 0
        j = a[-1][1] - 1
        for i in (1, 2):
            for l in range(j + 1):
                word(out, a[:-1] + ((i + 2, l), (i, j - l)), v * q[i - 1] * comb(j, l))
    return out


def pol(x):
    return P([fmpq(x.numerator, x.denominator)])


def interpol(op, m, deg=None):
    # Q0 is linear, Q2 uses only 1,z^3, Q4 only 1,z^5, quotient quadratic.
    b = op(m, (1, 0))
    d = op(m, (1, 1))
    a = {} if deg else op(m, (1, -1))
    ans = {}
    for j in set(b) | set(d) | set(a):
        x, y, t = pol(b.get(j, 0)), pol(d.get(j, 0)), pol(a.get(j, 0))
        v = (
            x + (y - x) * z**deg
            if deg
            else x + (y - t) * z / 2 + ((y + t) / 2 - x) * z * z
        )
        if v:
            ans[j] = v
    return ans


def compose(*pairs):
    out = {}
    for left, right in pairs:
        for j, v in right.items():
            for k, w in left[j].items():
                add(out, k, v * w)
    return out


def code(f):
    return ",".join(map(str, f.coeffs()))


def fourth_receipt(D, T, U):
    # External comparison only, performed after the rank calculation.
    import ast

    data = json.loads((Path(__file__).with_name("fourth.json")).read_text())
    order = ["B", "p0", "p1", "s0", "s1", "c"]

    def polynomial(text):
        def convert(n):
            if isinstance(n, ast.Name) and n.id == "z":
                return z
            if isinstance(n, ast.Constant) and type(n.value) is int:
                return P([n.value])
            if isinstance(n, ast.UnaryOp) and isinstance(n.op, ast.USub):
                return -convert(n.operand)
            assert isinstance(n, ast.BinOp)
            a = convert(n.left)
            if isinstance(n.op, ast.Pow):
                assert isinstance(n.right, ast.Constant)
                return a**n.right.value
            b = convert(n.right)
            if isinstance(n.op, ast.Mult):
                return a * b
            if isinstance(n.op, ast.Add):
                return a + b
            assert isinstance(n.op, ast.Sub)
            return a - b

        return convert(ast.parse(text, mode="eval").body)

    def read(items):
        out = {}
        for label, p in items:
            letters = tuple(
                (order.index(k), int(j))
                for k, j in (s.split(".") for s in label.split())
            )
            word(out, letters, polynomial(p))
        return out

    target = lift["TARGET"]
    assert len(data["input"]) == len(U) == 30
    for label, p in zip(data["input"], [P([1]), P([-1]), z**5, -(z**5)] + [P([])] * 26):
        assert compose((U, read([(label, "75")]))).get(target, 0) == p
    incoming = read(
        [
            ("B.0 B.0 B.0 B.0 B.0 p0.0 s0.0", "-3"),
            ("B.0 B.0 B.0 B.0 B.0 p1.0 s1.0", "-3*z"),
        ]
    )
    assert not compose((D, incoming))
    x = read(
        [
            ("B.0 B.0 p0.1 p1.1 s0.0 s1.0", "3"),
            ("B.0 B.0 B.0 c.1 p0.1 s0.0", "1"),
            ("B.0 B.0 B.0 c.1 p1.1 s1.0", "-1"),
        ]
    )
    assert not compose((D, x))

    # Rebuild the five signed minors in the reference ordering. Each determinant
    # has degree at most its size, so checking size+1 nodes includes z=0.
    def old(m):
        o = {0: 0, 5: 1, 1: 2, 2: 3, 3: 4, 4: 5}
        tag = tuple(sorted((o[k], j) for k, j in m))
        return tag, (-1) ** (sum(k == 5 for k, j in m) * sum(k in (3, 4) for k, j in m))

    def ordered(r):
        return sorted(basis[r, 4], key=old)

    sizes = []
    for r, minor in zip([0, 1, 2, 3, 1], data["minors"], strict=True):
        src = ordered(r)
        tgt = ordered(r + 1)
        columns = [{a: f * old(m)[1] * old(a)[1] for a, f in D[m].items()} for m in src]
        if minor["shape"][1] == len(src) + 1:
            columns.append({m: f * old(m)[1] / 3 for m, f in x.items()})
        assert minor["shape"] == [len(tgt), len(columns)]
        rows, cols = minor["rows"], minor["columns"]
        det = polynomial(minor["determinant"])
        n = len(rows)
        assert len(cols) == n and det.degree() <= n
        for u in range(n + 1):
            assert fmpq_mat(
                n, n, [columns[j].get(tgt[i], P([]))(u) for i in rows for j in cols]
            ).det() == det(u)
        sizes.append(n)
    expected = {"primitive": 180 * z * z, "descent": 60 * z, "incoming": P([3])}
    for k, p in expected.items():
        assert polynomial(data[k]["denominator"]) == p
    pre, y, c = (
        read(data[key]["numerators"]) for key in ("incoming", "primitive", "descent")
    )
    assert not compose((D, pre), (T, incoming))
    assert not compose((D, y), (T, {m: 60 * z * z * v for m, v in x.items()}))
    for m in basis[2, 2]:
        assert sum(c.get(j, 0) * v for j, v in D[m].items()) == 60 * z * T[m].get(
            target, 0
        )
    result = compose((U, {m: 60 * z * z * v for m, v in x.items()}), (T, y))
    assert result[target] == -30 * z * (z**4 - 1) * (z**3 + 1)
    return dict(
        minors=sizes,
        compared=len(U),
        incoming=len(pre),
        primitive=len(y),
        descent=len(c),
        tested_descent=len(basis[2, 2]),
    )


def replay():
    D = {}
    T = {}
    U = {}
    K = {}
    kb = defaultdict(list)
    for (r, a), mon in basis.items():
        for m in mon:
            D[m] = interpol(lift["classical"], m, 1)
            T[m] = interpol(lift["two"], m, 3)
            if (r, a) == (2, 4):
                U[m] = interpol(lift["four"], m, 5)
            if all(1 <= k <= 4 for k, j in m):
                K[m] = interpol(level, m)
                kb[r].append(m)
    for m in D:
        assert not compose((D, D[m]))
        assert not compose((D, T[m]), (T, D[m]))
    for m in K:
        assert not compose((K, K[m]))
    for m in basis[1, 4]:
        assert not compose((U, D[m]), (T, T[m]))

    report = {}
    bad = set()

    def record(name, columns):
        piv = diag(columns)
        count = Counter()
        for f in piv:
            if f.degree() == 0:
                continue
            for g, h in f.factor()[1]:
                # Count a pivot just once even at a multiple root.
                count[code(g / g.leading_coefficient())] += 1
        bad.update(count)
        report[name] = dict(rank=len(piv), loss=dict(sorted(count.items())))

    for (r, a), words in sorted(basis.items()):
        record(f"D{r}{a}", [D[m] for m in words])
        if a >= 2:
            record(
                f"T{r}{a}",
                [D[m] | T[m] for m in words]
                + [D[m] for m in basis.get((r, a - 2), [])],
            )
        if a >= 4:
            record(
                f"S{r}{a}",
                [D[m] | compose((T, T[m])) for m in words]
                + [D[m] for m in basis.get((r + 1, a - 4), [])],
            )
    for r, words in sorted(kb.items()):
        record(f"K{r}", [K[m] for m in words])
    record(
        "U24",
        [D[m] | T[m] | U[m] for m in basis[2, 4]]
        + [D[m] | T[m] for m in basis[2, 2]]
        + [D[m] for m in basis[2, 0]],
    )

    def assemble(s):
        def rank(name):
            d = report.get(name, {})
            return d.get("rank", 0) - d.get("loss", {}).get(s, 0)

        def d(r, a):
            return rank(f"D{r}{a}")

        def t(r, a):
            return (
                rank(f"T{r}{a}") - d(r, a) - d(r, a - 2)
                if a >= 2 and (r, a) in basis
                else 0
            )

        def k(r):
            return rank(f"K{r}")

        h = {}
        e = {}
        arrows = {}
        for (r, a), mon in sorted(basis.items()):
            h[r, a] = len(mon) - d(r, a) - d(r - 1, a)
            e[r, a] = h[r, a] - t(r, a) - t(r - 1, a + 2)
            if a >= 4:
                assert rank(f"S{r}{a}") == d(r, a) + d(r + 1, a - 4)
            if t(r, a):
                arrows[f"{r},{a}"] = t(r, a)
            assert min(t(r, a), h[r, a], e[r, a]) >= 0

        def series(sheet):
            return [sum(v for (r, a), v in sheet.items() if r == j) for j in range(6)]

        d4 = rank("U24") - rank("T24") - rank("T22") + d(2, 2)
        high = {f"{r},{a}": n for (r, a), n in e.items() if a >= 4 and n}
        assert high == ({} if s == "0,1" else {"2,4": 1})
        assert d4 == int(s == "generic") and not t(1, 6)
        final = series(e)
        final[2] -= d4
        final[3] -= d4
        cl = [len(kb.get(r, [])) - k(r) - k(r - 1) for r in range(6)]
        defect = {"generic": 0, "0,1": 0, "-1,1": 2, "1,1": 1, "1,0,1": 2, "1,-1,1": 1}[
            s
        ]
        assert [j - u for j, u in zip(final, cl)] == [0, 0, defect, defect, 0, 0]
        return dict(
            factor=s,
            H=series(h),
            d2=arrows,
            E3=series(e),
            high=high,
            d4=d4,
            final=final,
            K=cl,
        )

    assert bad == {"0,1", "1,1", "-1,1", "1,0,1", "1,-1,1"}
    zero = [sum(len(w) for (r, a), w in basis.items() if r == j) for j in range(6)]
    return dict(
        both_zero=zero,
        cases=[assemble(s) for s in ["generic"] + sorted(bad)],
        dimensions={f"{r},{a}": len(m) for (r, a), m in sorted(basis.items())},
        quotient_dimensions=[len(kb.get(r, [])) for r in range(6)],
        ranks=report,
        fourth=fourth_receipt(D, T, U),
    )


if __name__ == "__main__":
    print(json.dumps(replay(), indent=2))
