"""Marked complete graph census and direct original-edge verification."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from importlib import import_module
from itertools import combinations, permutations, product
from math import prod
from pathlib import Path
import json, re, subprocess, sys, tempfile

old = import_module("2026-12-13-k5-three")
home = old.home
edges = old.edges
P = old.P


def census():
    """Test all 1022 proper core subsets. Orbit only under the edge stabilizer."""
    import numpy as np

    rows = [a for a in product((1, 2, 3), repeat=10) if sum(a) == 19]
    family = np.array(rows, dtype=np.int16)
    tests = []
    for mask in range(1, 1023):
        parent = list(range(5))
        loops = 0
        for j, (u, v) in enumerate(edges):
            if mask >> j & 1:
                if parent[u] == parent[v]:
                    loops += 1
                else:
                    parent = [parent[u] if h == parent[v] else h for h in parent]
        tests.append(([int(mask >> j & 1) for j in range(10)], 3 * loops))
    for incidence, threshold in tests:
        if threshold:
            family = family[family @ np.array(incidence, dtype=np.int16) > threshold]
    labelled = {tuple(map(int, v)) for v in family.tolist()}
    assert len(labelled) == 4680

    def action(p):
        return tuple(edges.index(tuple(sorted((p[u], p[v])))) for u, v in edges)

    group = [action(p) for p in permutations(range(5))]
    fixed = [g for g in group if g[0] == 0]
    assert len(fixed) == 12
    representatives = {}
    seen = set()
    for L in sorted(labelled):
        if L in seen:
            continue
        orbit = {tuple(L[k] for k in g) for g in fixed}
        assert not orbit & seen and orbit <= labelled and L == min(orbit)
        seen.update(orbit)
        representatives[L] = len(orbit)
    assert len(representatives) == 437
    originals = sorted(
        {min(tuple(L[k] for k in g) for g in group) for L in representatives}
    )
    assert len(originals) == 54
    expected = {}
    for L in representatives:
        changes = [(tuple(L[k] for k in g), g.index(0)) for g in group]
        start, mark = min(changes)
        expected[L] = (originals.index(start), mark, representatives[L])
    return expected


def points(cases, matrices):
    """Original cofactor at two non-grid points and a second marked conductance."""
    import numpy as np

    sys.path[:0] = [str(home), str(home.parents[3] / "code")]
    import rank

    digits = np.array(
        [[0, 6, 7, 9, 13, 10, 12, 8, 11], [0, 11, 10, 8, 6, 12, 9, 14, 16]],
        dtype=np.int8,
    )
    prepared = np.empty((len(digits), 37), dtype=np.uint32)
    result = np.empty(len(digits), dtype=np.uint32)
    dll = rank.lib()
    dll.prepare(len(digits), digits, prepared)
    evidence = []
    for idx, L in enumerate(cases):
        geo = old.geometry(L)
        for j, rows in enumerate(matrices):
            coeff, fac = rank.blocks(L, -j - 1)
            dll.values(len(digits), prepared, coeff, fac, result)
            for m, (base, k) in enumerate([(0, 1), (0, 23), (1, 1)]):
                g = [k] + [int(a) + 1 for a in digits[base]]
                value = old.direct(L, geo, g, idx + 7 * j + 3 * m, rows)
                assert value == result[base], (idx, j, m, L, value, result[base])
                evidence.append(value)
    return dict(
        tests=len(evidence),
        nonzero=sum(bool(x) for x in evidence),
        sha256=sha256(json.dumps(evidence).encode()).hexdigest(),
    )


def independent(cases, matrices, table_hash):
    """Contract selected new rows with the independent cycle-space interpolation."""
    path = home.parents[1] / "k5/tables/K5_q9.json"
    table = path.read_bytes()
    assert sha256(table).hexdigest() == table_hash
    selected = []
    for k in [1, 2, 3]:
        choices = sorted(
            L for L, (index, mark, size) in cases.items() if L[0] == k and mark
        )
        selected.extend([choices[0], choices[len(choices) // 2], choices[-1]])
    records = []
    with tempfile.TemporaryDirectory() as work:
        exe = Path(work) / "cycle"
        helper = Path(old.__file__).with_suffix(".cpp").read_text()
        prefix, mark, _ = helper.partition("int main(){")
        assert mark
        (Path(work) / "cycle-audit.hpp").write_text(prefix)
        subprocess.run(
            [
                "c++",
                "-O3",
                "-std=c++17",
                "-I",
                work,
                str(Path(__file__).with_suffix(".cpp")),
                "-o",
                str(exe),
            ],
            check=True,
        )
        with tempfile.TemporaryFile(mode="w+") as f:
            print(" " * 1023, file=f)
            n = 0
            for m in re.finditer(
                rb'\[\[[1-8](?:,[1-8]){9}\],"[^"]*",\{[^}]*\}\]', table
            ):
                a, _, channels = json.loads(m[0])
                row = []
                for ch in ("1", "z3", "z5"):
                    v = Fraction(channels.get(ch, 0))
                    row.append(v.numerator * pow(v.denominator, -1, P) % P)
                print(*a, *row, file=f)
                n += 1
            assert n == 136940
            del table
            for L in selected:
                f.seek(0)
                print(old.geometry(L, False), *L, file=f)
                for rows in matrices:
                    for i, row in enumerate(rows):
                        if i != 4:
                            print(*(x if i < 4 else x // P for x in row), file=f)
                assert f.tell() < 1024
                print(" " * (1023 - f.tell()), file=f)
                f.seek(0)
                header, *rest = subprocess.check_output([str(exe)], stdin=f).split(
                    b"\n", 4
                )
                nodes, supported = map(int, header.split())
                vals = [list(map(int, line.split())) for line in rest[:3]]
                assert len(rest[3]) == 12 * supported
                records.append(
                    dict(
                        lengths=list(L),
                        nodes=nodes,
                        supported=supported,
                        residues=vals,
                        sha256=sha256(rest[3]).hexdigest(),
                    )
                )
    return records


def local(tree):
    from flint import fmpq as Q, fmpq_mat as Matrix
    from math import comb, factorial

    H = 3
    size = {}
    nodes = []

    def classify(t, key):
        if type(t) == int:
            data = (1, 0, t)
        else:
            nodes.append(key)
            a, r, m = classify(t[0], key + "a")
            b, s, n = classify(t[1], key + "b")
            k = int(a + b > H)
            data = (a + b - H * k, r + s + k, m + n)
        size[key] = data
        return data

    L, r, m = classify(tree, "")
    powers = {}
    junction = []
    labels = {}

    def assign(key, dirs):
        labels[key] = dirs
        if key not in nodes:
            return
        a, i, u = size[key + "a"]
        b, j, v = size[key + "b"]
        if a + b <= H:
            junction.append(key)
            powers[key] = (a - 1, b - 1)
            assign(key + "a", dirs[: a - 1])
            assign(key + "b", dirs[a:])
        else:
            powers[key] = (H - a + i + u, H - b + j + v)
            spare = [c for c in (1, 2) if c not in dirs]
            n = a - 1 - len(dirs)
            assign(key + "a", dirs + spare[:n])
            assign(key + "b", dirs + spare[n:])

    assign("", list(range(1, L)))
    assert len(junction) + r == len(nodes)

    def point(x, t, h):
        # Compute the actual voltage and left-branch currents without pivoting.
        def add(a, b):
            return [u + v for u, v in zip(a, b)]

        def mul(t, v):
            return [t * c for c in v]

        def visit(key, flow):
            zero = [Q(0)] * 3
            if key not in nodes:
                return zero, flow, [], flow[0] ** size[key][2]
            f = t[key]
            if key in junction:
                A, p, a, w = visit(key + "a", flow)
                J = labels[key][size[key + "a"][0] - 1]
                inp = add(flow, A)
                inp[J] += h[key]
                B, q, b, z = visit(key + "b", inp)
                return (
                    add(A, add(B, [h[key] * int(c == J) for c in range(3)])),
                    add(mul(f, p), mul(1 - f, q)),
                    a + b,
                    w * z,
                )
            # Infer the split from equality of the two voltage drops.
            p = visit(key + "a", zero)[1]
            q = visit(key + "b", zero)[1]
            left = add(mul(f, add(flow, q)), mul(f - 1, p))
            right = add(flow, mul(-1, left))
            A, p, a, w = visit(key + "a", left)
            B, q, b, z = visit(key + "b", right)
            assert mul(1 - f, p) == mul(f, q)
            return add(A, B), mul(1 / f, p), left + a + b, w * z

        S, D, Y, w = visit("", [x, Q(0), Q(0)])
        return [D[j] for j in labels[""]] + Y, w

    samples = []
    for bump in (2, 7):
        x = Q(bump, bump + 5)
        t = {k: Q(j + bump + 1, 3 * j + bump + 4) for j, k in enumerate(nodes)}
        total = Q(0)
        for marks in product((0, 1), repeat=len(junction)):
            h = dict(zip(junction, marks))
            w = point(x, t, h)[1]
            columns = []
            for key in nodes:
                f = point(x, t | {key: Q(1, 3)}, h)[0]
                g = point(x, t | {key: Q(2, 3)}, h)[0]
                columns.append([3 * (a - b) for a, b in zip(g, f)])
            total += (-1) ** marks.count(0) * Matrix(columns).det() * w
        predicted = x ** (r + m) * prod(
            t[k] ** a * (1 - t[k]) ** b for k, (a, b) in powers.items()
        )
        assert abs(total) == predicted
        samples.append(str(total))

    def integral(a, b):
        return sum(Fraction((-1) ** i * comb(b, i), a + i + 1) for i in range(b + 1))

    ratio = (
        factorial(L - 1)
        * prod(integral(*q) for q in powers.values())
        * integral(H - L + r + m, 6 + L - 2)
        / integral(H - L, 6 + L - 2)
    )
    return dict(
        length=L,
        added_loops=r,
        marks=m,
        ratio=str(ratio),
        samples=samples,
        determinants=2 ** (len(junction) + 1),
    )


def verify():
    x = json.loads((home / "networks/marked.json").read_bytes())
    archive = json.loads((home / "dipole.json").read_bytes())
    assert x["prime"] == P and archive["period_sha256"] == x["period_sha256"]
    assert (
        x["matrices"]
        == archive["source_matrices"]
        == [old.source(j) for j in (-1, -2, -3)]
    )
    cases = census()
    d = {tuple(y["lengths"]): y for y in x["cases"]}
    assert len(d) == len(x["cases"]) == len(cases)
    dets = []
    for L, (idx, mark, size) in cases.items():
        item = d[L]
        assert (item["index"], item["mark"], item["orbit"]) == (idx, mark, size)
        assert len(item["residues"]) == 3 and all(
            len(y) == 3 and all(0 <= v < P for v in y) for y in item["residues"]
        )
        det = old.reduce([row[:] for row in item["residues"]])
        assert 0 < det == item["det"]
        dets.append(det)
    for row in archive["cases"]:
        z = d[tuple(row["lengths"])]
        assert (
            not z["mark"]
            and z["residues"] == row["coefficients_mod_p"]
            and z["det"] == row["determinant"]
        )
    networks = []
    for row in json.loads((home / "networks/factors.json").read_bytes())["samples"]:
        out = local(row["expression"])
        assert all(out[k] == v for k, v in row.items() if k != "expression")
        networks.append(out)
    evidence = points(cases, x["matrices"])
    integration = independent(cases, x["matrices"], x["period_sha256"])
    for r in integration:
        z = d[tuple(r["lengths"])]
        assert all(z[k] == r[k] for k in ("residues", "sha256"))
        assert r["nodes"] == x["nodes"] and r["supported"] == x["supported"]
    return dict(
        marked=len(cases),
        lengths=dict(Counter(L[0] for L in cases)),
        labelled=sum(y[2] for y in cases.values()),
        previous=len(archive["cases"]),
        determinants=len(dets),
        minimum=min(dets),
        maximum=max(dets),
        original=evidence,
        integration=integration,
        networks=networks,
    )


if __name__ == "__main__":
    print(json.dumps(verify(), sort_keys=True, indent=1))
