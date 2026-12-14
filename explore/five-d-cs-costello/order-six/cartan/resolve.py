"""Fourth-loop trace coefficients from one symmetric source in addition to the three fixed tests."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from itertools import permutations
from math import gcd
from pathlib import Path
import json, sys, subprocess, tempfile
from hashlib import sha256
from four import q, primitive, HERE

SOURCE = ((1, 0), (0, 1), (1, -2), (-2, 1))


def rows(index):
    entries = q.colors[index]
    tables = {(x["vertex"],) * 2: x["tensor"] for x in entries["one_order_two"]}
    tables.update({tuple(x["vertices"]): x["tensor"] for x in entries["two_order_one"]})
    assert set(tables) == set(q.PAIRS)
    for pair in q.PAIRS:
        values = [[0] * 7 for _ in range(3)]
        for row in tables[pair]:
            traces = row["trace"]
            if len(traces) == 1:
                _, a, m, b = traces[0]
                if a > b:
                    continue
            else:
                m = traces[0][1]
            for d, c in row["rank_coefficients"]:
                if pair[0] == pair[1]:
                    values[m - 1][d] -= 10 * c
                    values[m - 1][d + 2] -= 3 * c
                else:
                    values[m - 1][d + 2] -= 5 * c
        s = list(map(sum, zip(*values)))
        assert (
            not s[0]
            and s[1] == 6 * s[2]
            and all(v[0] + v[1] == 2 * s[2] for v in values)
        )
        yield s, values


def modes(index):
    data = list(rows(index))
    for w in permutations(range(4)):
        if w[0] & 1:
            continue
        group = w.index(w[0] ^ 1) - 1
        mat = defaultdict(lambda: [0] * 55)
        for j, (s, t) in enumerate(data):
            for d in range(2, 7):
                mat["sum", d][j] = s[d] * q.parity(w)
            for d in (3, 5):
                mat["matching", d][j] = t[group][d] * q.parity(w)
        requests = []
        for k, row in sorted(mat.items()):
            if not any(row):
                continue
            g = gcd(*row)
            requests.append(((*k, g), [c // g for c in row]))
        if requests:
            yield [SOURCE[i] for i in w], requests


def compute(index, exe, worker):
    red = q.Reduction(q.graphs[index])
    moments = q.moment_data(red)
    # Stream one resistance channel at a time. Entries are strictly
    # increasing base-five codes for the first eight exponents.
    totals = defaultdict(lambda: [0] * (5**8))
    dig = sha256()
    checks = 0
    for s, channels in modes(index):
        data = q.pack(red, s, channels, moments)
        with tempfile.TemporaryFile() as raw:
            subprocess.run([exe], input=data.encode(), stdout=raw, check=True)
            raw.seek(0)
            for (key, _), line, z in zip(
                channels, raw, q.reference(red, s, channels), strict=True
            ):
                dig.update(line)
                parts = iter(line.split())
                current = totals[key[:2]]
                actual = 0
                last = -1
                for code, coeff in zip(parts, parts, strict=True):
                    i, t = int(code), int(coeff)
                    assert i > last and t
                    last = i
                    current[i] += t * key[2]
                    actual += t * q.sample(i)
                assert actual == z, (key, s)
                checks += 1
    del current
    group = tuple(q.symmetries(red))
    degrees = tuple(1 + len(g) for g in red.groups)
    # The omitted permutation (01)(23) doubles all terms. Couplings use /20.
    norm = 10 * q.SCALE * q.graphs[index]["aut"]
    out = []
    q.sample.cache_clear()
    for key in sorted(totals):
        poly = totals.pop(key)
        grouped = defaultdict(int)
        for i, c in enumerate(poly):
            if c:
                a = tuple(x + y for x, y in zip(degrees, q.powers(i)))
                grouped[q.canonical(group, a)] += c
        del poly
        grouped = {a: F(c, norm) for a, c in sorted(grouped.items()) if c}
        if not grouped:
            continue
        if index >= 11:
            result, stats = primitive.integrate(red.core, grouped, worker)
        else:
            result, stats = worker.integrate(red.core, "15/2", grouped)
        assert set(result) <= {"sqrtpi^4", "sqrtpi^8"}
        out.append(
            [
                *key,
                len(grouped),
                *[str(result.get(s, "0")) for s in ("sqrtpi^4", "sqrtpi^8")],
            ]
        )
    return dict(graph=index, checks=checks, digest=dig.hexdigest(), rows=out)


def generate(scratch, first, last):
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp) / "resolve"
        subprocess.run(
            [
                "g++",
                "-O3",
                "-std=c++17",
                "-fsanitize=signed-integer-overflow",
                "-fno-sanitize-recover=all",
                str(q.HERE / "quadratic.cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        for i in range(first, last + 1):
            filename = scratch / f"resolve-{i}.json"
            if filename.exists():
                continue
            worker = q._BulkPeriodWorker(timeout=1800)
            try:
                row = compute(i, exe, worker)
                filename.with_suffix(".tmp").write_text(json.dumps(row, sort_keys=True))
                filename.with_suffix(".tmp").replace(filename)
                print(
                    i,
                    row["checks"],
                    sum(r[2] for r in row["rows"]),
                    flush=True,
                    file=sys.stderr,
                )
            finally:
                worker.close()
                for f in (
                    q.canonical,
                    q.powers,
                    q.sample,
                    primitive.period,
                    primitive.kernel,
                    primitive.two_stars,
                ):
                    f.cache_clear()


def evaluation(source, matching):
    def br(i, j):
        (a, b), (c, d) = source[i], source[j]
        return a * d - b * c

    x, y, z = br(0, 1), br(0, 2), br(1, 2)
    t = [(x + y - z) ** 2, (x + y + z) ** 2, (-x + y + z) ** 2] * 2
    u, v, w = t[matching - 1 : matching + 2]
    X = v**3 - w**3
    Y = u * (v**2 - w**2)
    Z = u * u * (v - w)
    T = v * w * (v - w)
    return F(-X - 15 * (Y + Z), 32), Y + Z, Y + T, Y - Z - T


def calibration():
    from flint import fmpz_mat

    paired = ((1, 0), (-1, 0), (0, 1), (0, -1))
    old = ((1, 0), (0, 1), (1, 1), (-2, -2))
    paired_row = (2, 0, 0, 0)
    cartan_row = (6, -12, -12, 0)
    old_row = (64, -88, -152, 0)
    last_row = (126, 0, -768, 768)
    assert evaluation(paired, 2) == paired_row
    assert evaluation(old, 2) == old_row
    assert evaluation(SOURCE, 1) == last_row
    assert tuple(map(sum, zip(*(evaluation(SOURCE, j) for j in range(1, 4))))) == (
        0,
        0,
        0,
        2304,
    )
    for j in (1, 2):
        derivative = [0] * 4
        # central derivative of a polynomial of degree at most six
        for step, weight in [(1, 45), (2, -9), (3, 1)]:
            for sign in (1, -1):
                a = sign * step if j == 2 else 0
                b = -sign * step if j == 1 else 0
                r = evaluation(((a, b), (1, 0), (0, 1), (-1 - a, -1 - b)), j)
                for k, v in enumerate(r):
                    derivative[k] -= weight * sign * v
        assert tuple(F(x) / 60 for x in derivative) == cartan_row

    def block(r):
        return abs(
            int(fmpz_mat([list(x[:3]) for x in (paired_row, cartan_row, r)]).det())
        )

    d = block(old_row) ** 4 * block(last_row) ** 2 * 2304**5
    assert d == 1536**4 * 18432**2 * 2304**5
    return d


def old_records():
    loc = HERE.parent
    old = [
        json.loads((loc / "quadratic" / f"graph{i:02}.json").read_text())
        for i in range(50)
    ]
    single = [
        json.loads(s)
        for s in (loc / "paired/quadratic_all.jsonl").read_text().splitlines()
    ]
    double = [
        json.loads(s)
        for s in (loc / "paired-extra/double_four.jsonl").read_text().splitlines()
    ]
    for i, rows in enumerate(zip(old, single, double, strict=True)):
        assert all(
            r["graph"] == i
            and r["aut"] == q.graphs[i]["aut"]
            and r["chains"] == q.graphs[i]["chains"]
            for r in rows
        )
    return old, single, double


def decode(index, records, cartan, fresh):
    import four

    vel = four.assemble(cartan)
    old, single, double = [v[index]["combined"] for v in records]
    new = {(typ, d): [F(a), F(b)] for typ, d, n, a, b in fresh["rows"]}
    assert index == cartan["graph"] == fresh["graph"]

    def lookup(k, d, j):
        return new.get((k, d), [F(0), F(0)])[j]

    coeff = [[[F(0)] * 2 for c in range(4)] for d in range(7)]
    for j in range(2):
        for d in (0, 2, 3, 4, 5, 6, 1):
            s = d if d != 1 else 2
            sigma = (6 if d == 1 else 1) * lookup("sum", s, j) / 2304
            a = F((double if d % 2 else single)[str(d)][j]) / 2
            bc = (6 * a - vel[6, d, j]) / 12
            if d % 2 == 0:
                c = (64 * a - 88 * bc - F(old[str(d)][j])) / 64
            elif d != 1:
                c = (126 * a + 768 * sigma - lookup("matching", d, j)) / 768
            else:
                c = -coeff[0][2][j]
            for cix, v in enumerate((a, bc - c, c, sigma)):
                coeff[d][cix][j] = v
        assert not coeff[0][3][j] and coeff[1][3][j] == 6 * coeff[2][3][j]
        assert all(coeff[0][k][j] + coeff[1][k][j] == 0 for k in (0, 1, 2))
    return coeff


def fixed_rank(independent):
    """Small traceless words. Columns are three paired orientations and three products."""
    from flint import fmpz_mat

    def multiply(a, b):
        out = defaultdict(int)
        for (i, j), x in a.items():
            for (k, l), y in b.items():
                if j == k:
                    out[i, l] += x * y
        return out

    def trace(a):
        return sum(c for (i, j), c in a.items() if i == j)

    def unit(i, j):
        return {(int(i), int(j)): 1}

    def tests(labels):
        words = [
            unit(*ij) if ij != "H" else {(1, 1): 1, (2, 2): -1} for ij in labels.split()
        ]
        assert all(trace(x) == 0 for x in words)
        for v in permutations(words[1:]):
            a = words[0]
            r = []
            d = []
            for k, b in enumerate(v):
                x, y = v[(k + 1) % 3], v[(k + 2) % 3]
                r.append(
                    trace(multiply(multiply(a, x), multiply(b, y)))
                    + trace(multiply(multiply(a, y), multiply(b, x)))
                )
                d.append(trace(multiply(a, b)) * trace(multiply(x, y)))
            yield r + d

    n2 = list(tests("12 21 H H"))
    n3 = list(tests("12 23 32 21"))
    n4 = list(tests("12 23 34 41")) + list(tests("12 21 34 43"))
    assert all(
        all(row[i] == sum(row[3:]) - 2 * row[i + 3] for i in range(3)) for row in n2
    )
    assert all(sum(row[:3]) == sum(row[3:]) for row in n3)
    ranks = [fmpz_mat(z).rank() for z in (n2, n3, n4)]
    assert ranks == [3, 5, 6]
    # Scalar tests using actual matrix units and integer plane waves.
    # The two trace triples in each row are read in matching order.
    probes = (("12 21 32 23", "12 32 21 23"), ("12 23 34 41", "12 34 21 43"))
    sources = [((1, 0), (0, 1), (a, a), (-1 - a, -1 - a)) for a in (1, 2, 3)]
    assert all(not any(evaluation(s, 1)) and not evaluation(s, 2)[3] for s in sources)
    assert (
        fmpz_mat([[int(x) for x in evaluation(s, 2)[:3]] for s in sources]).det()
        == 13271040
    )

    def probe(n, trace, source):
        def column(d, c):
            x = sum(
                trace[3 * (d % 2) + m] * evaluation(source, m + 1)[c] for m in range(3)
            )
            return n**d * x

        out = []
        for d, c in independent:
            value = column(d, c)
            if d == 0:
                value -= column(1, c)
            if d == 2 and c == 3:
                value += 6 * column(1, c)
            assert value == int(value)
            out.append(int(value))
        return out

    matrix = []
    for n in (3, 4, 5):
        for j, labels in enumerate(probes[int(n > 3)]):
            trace_row = next(tests(labels))
            if n == 3:
                assert trace_row == [[0, 1, 0, 1, 0, 0], [1, 0, 0, 0, 1, 0]][j]
            else:
                assert trace_row == [[0, 1, 0, 0, 0, 0], [0, 0, 0, 0, 1, 0]][j]
            for source in sources + ([] if n == 3 and j == 1 else [SOURCE]):
                matrix.append(probe(n, trace_row, source))
    det = int(fmpz_mat(matrix).det())
    assert len(matrix) == 23 and det == -(2**186 * 3**57 * 5**20 * 7**7)
    return dict(
        trace_rank=ranks,
        alternating_rank=[4, 7, 8],
        probes_345=dict(counts=[7, 8, 8], determinant=str(det)),
    )


def table(records):
    from flint import nmod_mat

    base = HERE.parent
    old = old_records()
    four = json.loads((HERE / "four.json").read_text())["graphs"]
    assembled = [[[F(0), F(0)] for _ in range(4)] for _ in range(7)]
    grid = []
    for i, row in enumerate(records):
        values = decode(i, old, four[i], row)
        grid.append(values)
        for d in range(7):
            for c in range(4):
                for k in range(2):
                    assembled[d][c][k] += values[d][c][k]
    assert len(records) == 50
    tensor = json.loads((base / "tensor/components.json").read_text())
    assert tensor["add_unknown_to_column_zero"] == [2, 4, 6]
    total = tensor["rows"]
    bare = [
        [[F(total[d][c][k]) - assembled[d][c][k] for k in range(2)] for c in range(4)]
        for d in range(7)
    ]

    def stringify(t):
        return [[[str(a), str(b)] for a, b in row] for row in t]

    p = 1000000007
    independent = [(d, c) for d in (0, 2, 3, 4, 5, 6) for c in range(4) if d or c != 3]

    def residue(x):
        return x.numerator * pow(x.denominator, -1, p) % p

    def minor(A):
        # Pivot rows of the transpose are indices in the original list.
        reduced = nmod_mat(A, p).transpose().rref()[0].tolist()
        keep = [next(j for j, v in enumerate(row) if v) for row in reduced if any(row)]
        assert len(keep) == len(A[0])
        det = int(nmod_mat([A[i] for i in keep], p).det())
        assert det
        return dict(rows=keep, determinant=det)

    scalar = [
        [residue(row[d][c][j]) for j in (0, 1) for d, c in independent] for row in grid
    ]
    first = minor([v[:23] for v in scalar])
    assert first == dict(rows=list(range(23)), determinant=764570552)
    # There are 38 period coordinates strictly below d=6 and
    # only six graphs have nonzero support at d=6.
    top = [i for i, row in enumerate(grid) if any(x for pair in row[6] for x in pair)]
    assert top == [0, 3, 12, 16, 23, 35]
    assert all(
        nmod_mat([v[j : j + 23] for v in scalar], p).rank() == 23 for j in (0, 23)
    )
    expanded = minor([v[:44] for v in scalar])
    assert expanded == dict(rows=list(range(44)), determinant=827103215)
    cert = dict(prime=p, first=first, expanded=expanded, top_support=top)

    def polynomial(data, rank):
        return [
            6 * data[rank][0][j] - 12 * data[rank][1][j] - 12 * data[rank][2][j]
            for j in range(2)
        ]

    from sympy import sympify, symbols, Rational

    N, t = symbols("N pi2")
    residual = json.loads((HERE / "four.json").read_text())["six_loop_without_unknowns"]
    for rank in range(7):
        rx = (
            sympify(residual[rank % 2], locals={"pi2": t, "N": N})
            .expand()
            .coeff(N, rank)
        )
        r, s = polynomial(bare, rank)
        assert rx == Rational(r) + t * Rational(s)
    return dict(
        absolute_determinant=str(calibration()),
        columns=tensor["columns"],
        signed_four_loop=stringify(assembled),
        bare_six_loop=stringify(bare),
        add_to_bare_column_zero={"2": "c2", "4": "c4", "6": "c6"},
        integrated_rank=cert,
        fixed_rank=fixed_rank(independent),
        scalar_orbits=sum(t[2] for r in records for t in r["rows"]),
        checks=sum(r["checks"] for r in records),
        graphs=records,
    )


def run(root, first, last):
    generate(root, first, last)
    if first == 0 and last == 49:
        tables = [
            json.loads((root / f"resolve-{i}.json").read_text()) for i in range(50)
        ]
        print(json.dumps(table(tables), indent=2, sort_keys=True))


if __name__ == "__main__":
    p = ArgumentParser()
    p.add_argument("--scratch", type=Path)
    p.add_argument("--first", type=int, default=0)
    p.add_argument("--last", type=int, default=49)
    a = p.parse_args()
    if a.scratch:
        run(a.scratch, a.first, a.last)
    else:
        with tempfile.TemporaryDirectory() as tmp:
            run(Path(tmp), a.first, a.last)
