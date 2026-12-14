"""Full 18-segment verification of six-loop orbit sums and uncut rank bounds."""

from collections import defaultdict
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys

from flint import fmpz_mat, nmod_mat

base = (
    Path(__file__).resolve().parents[2] / "explore/five-d-cs-costello/order-six/cartan"
)
sys.path.insert(0, str(base))
import core
import shift
import soft

powers = (0, 3, 5, 2, 4, 6)


def automorphisms(E):
    A = [[0] * 10 for i in range(10)]
    for a, b in E:
        A[a][b] = A[b][a] = 1
    maps = soft.census.core_automorphisms(A)
    result = sorted(
        tuple(E.index(tuple(sorted((w[a], w[b])))) for a, b in E) for w in maps
    )
    assert len(set(result)) == len(maps)
    return result


def samples(g, E):
    # First orbit for each graph and full sets for 3 representative cores.
    group = automorphisms(E)
    result = []
    for seed in range(1, {65: 3, 64: 6, 50: 4}.get(g, 1) + 1):
        x = [
            1 + (37 * seed + 521 * k + 41 * k * k) * (13 * seed + 1283 * k + 1) % 10007
            for k in range(15)
        ]
        if len(group) > 16:
            x = [x[min(w[i] for w in group if w[seed] == seed)] for i in range(15)]
        orbit = sorted({tuple(x[i] for i in w) for w in group})
        result.append(orbit)
    return result


def build():
    source = (base.parent / "color-spans/values.cpp").read_text().split("int main()")[0]
    source = source.replace("F density(", "F velocity[12];\nF density(").replace(
        "F factor=scale;",
        "for(int i=0;i<12;++i)hol[i][0]=velocity[i];\nF factor=scale;",
    )
    driver = (base / "core_main.cpp").read_text()
    a = driver.index("        for (int pt=1;")
    b = driver.index("            F integrated", a)
    driver = driver[:a] + """        int points;
        std::cin >> points;
        for (int pt=0;pt<points;++pt) {
            F totals[15], jacobian=F(reciprocal).inverse();
            for (int k=0;k<15;++k) {
                std::cin >> totals[k].v;
                if(mark[k]) jacobian=jacobian*totals[k];
            }
""" + driver[b:]
    for x, y in [
        ("w[3][18]", "w[6][18]"),
        ("active[3]", "active[6]"),
        ("integrated[3]", "integrated[6]"),
        ("d<3;", "d<6;"),
    ]:
        driver = driver.replace(x, y)
    return source + driver


def planar_orders(E):
    neighbors = [[] for _ in range(10)]
    for a, b in E:
        neighbors[a].append(b)
        neighbors[b].append(a)
    assert all(len(s) == 3 for s in neighbors)
    hist = [0] * 8
    for mask in range(1 << 9):
        # Simultaneous reversal is immaterial, fix the last vertex.
        succ = {}
        for v, row in enumerate(neighbors):
            for j, u in enumerate(row):
                k = (j - 1 if mask >> v & 1 else j + 1) % 3
                succ[u, v] = v, row[k]
        faces = 0
        while succ:
            start = next(iter(succ))
            v = succ.pop(start)
            while v != start:
                v = succ.pop(v)
            faces += 1
        hist[faces] += 1
    return hist


def run(path):
    # Discard filters on interior velocities. Upper bounds use all 36 rows.
    all_rows, cores, _ = soft.collect()
    remaining, _, _ = soft.collect(shift.polynomial_tables())
    raw = defaultdict(list)
    stream = Path(path).read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((base / "star.json").read_bytes())["outputs_sha256"]
    )
    subset = {
        r[0] for line in stream.splitlines() if isinstance(r := json.loads(line), list)
    }
    assert len(subset) == 598 and 1308 not in subset
    for j, (g, m) in enumerate(sorted(all_rows)):
        if j not in subset and j != 1308:
            continue
        row = remaining[g, m]
        W = [[row[e, a][d] for e in range(18) for a in range(2)] for d in powers]
        D = 16 * row["scale"][0]
        _, edges = soft.census.expanded_graph(cores[g], [1 + i for i in m], 10)
        _, C, f = soft.frame(edges)
        assert all(0 <= abs(x) < core.P for row in W for x in row) and 0 < D < core.P
        raw[g].append((j, m, D, W, C, f))

    nodes, _ = core.nodes()
    head = (
        str(len(nodes))
        + "\n"
        + "".join(
            " ".join(
                str(v.numerator * pow(v.denominator, -1, core.P) % core.P) for v in s
            )
            + "\n"
            for s in nodes
        )
    )
    reference = json.loads((base / "orbits.json").read_bytes())
    assert reference["tests"] == list(powers) and reference["modulus"] == core.P
    result = {}
    total_count = 0
    with TemporaryDirectory() as tmp:
        f = Path(tmp)
        (f / "full.cpp").write_text(build())
        subprocess.run(
            ["g++", "-std=c++17", "-O3", "-o", str(f / "full"), str(f / "full.cpp")],
            check=True,
        )
        for g, rows in sorted(raw.items()):
            bounds = [list(z) for j, m, D, W, C, flows in rows for z in zip(*W)]
            known = fmpz_mat([v[:3] for v in bounds]).rank()
            total = fmpz_mat(bounds).rank()
            groups = samples(g, cores[g])
            batch = sum(groups, [])
            tail = str(len(batch)) + " " + " ".join(map(str, sum(batch, ()))) + "\n"
            seq = [head]
            for j, m, D, W, C, flows in rows:
                seq.append(
                    " ".join(map(str, [g, j, D, *m] + sum(C + flows + W, [])))
                    + " "
                    + tail
                )
            stdout = subprocess.check_output(
                [str(f / "full")], input="".join(seq), text=True
            )
            grid = [0] * len(batch) * 6
            for row, line in zip(rows, stdout.splitlines(), strict=True):
                k, j, *values = map(int, line.split())
                assert g == k and j == row[0] and len(values) == len(grid)
                grid = [(u + v) % core.P for u, v in zip(grid, values)]
            matrix = []
            for group in groups:
                n = 6 * len(group)
                matrix.append([sum(grid[d:n:6]) % core.P for d in range(6)])
                grid = grid[n:]
            assert not grid
            record = dict(
                known=known,
                total=total,
                sizes=list(map(len, groups)),
                matrix=matrix,
                numerator_sha256=sha256(stdout.encode()).hexdigest(),
            )
            result[g] = record
            check = reference["rows"][str(g)]
            assert (
                len(rows) == check["graphs"]
                and total == check["rank"]
                and known == check["known"]
            )
            assert (
                check["matrix"][: len(matrix)] == matrix
                and check["sizes"][: len(matrix)] == record["sizes"]
            )
            assert check["aut"] == len(automorphisms(cores[g]))
            hist = planar_orders(cores[g])
            assert bool(hist[7]) == check["planar"]
            if not hist[7]:
                assert all(not r[2] and not r[5] for r in bounds)
            if g == 65:
                assert all(5 * r[0] + 6 * r[1] == 0 for r in bounds)
            square = nmod_mat(
                [[row[i] for i in check["columns"]] for row in check["matrix"]], core.P
            )
            assert int(square.det()) == check["det"] != 0 and square.rank() == total
            assert (
                nmod_mat([row[:3] for row in check["matrix"]], core.P).rank() == known
            )
            total_count += len(rows) * len(batch)
            record["max_faces"] = max(i for i, v in enumerate(hist) if v)
            record["planar_orders"] = hist[7]
    assert sum(r["total"] - r["known"] for r in result.values()) == 33
    print(json.dumps(dict(placements=total_count, rows=result), indent=2))


if __name__ == "__main__":
    run(sys.argv[1])
