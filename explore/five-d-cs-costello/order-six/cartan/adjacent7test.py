"""Physical Cartan rows after the first exterior integration on six adjacent cores."""

from argparse import ArgumentParser
from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from math import prod
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys
import sympy as sp
from flint import nmod_mat
import core
import fold
import soft
import adjacent7

P = core.P
here = core.HERE


def evaluator(temp):
    # Signed insertion density and repeated marks as in fold.compile_run.
    source = (
        (here.parent / "color-spans" / "values.cpp").read_text().split("int main()")[0]
    )
    source = source.replace("F density(", "F velocity[12];\nF density(").replace(
        "F factor=scale;",
        "for(int i=0;i<12;++i)hol[i][0]=velocity[i];\nF factor=scale;",
    )
    code = (here / "core_main.cpp").read_text()
    a = code.index("        for (int pt=1;")
    b = code.index("            F integrated", a)
    code = code[:a] + """        int count;
        std::cin >> count;
        for (int pt=0;pt<count;++pt) {
            F totals[15], jacobian=F(reciprocal).inverse();
            for (int k=0;k<15;++k) {
                std::cin >> totals[k].v;
                for(int m=0;m<mark[k];++m) jacobian=jacobian*totals[k];
            }
            assert(std::cin);
""" + code[b:]
    a, b = code.index("                    if(mark[k]) {"), code.index(
        "                assert(endpoint"
    )
    code = code[:a] + """                    F last=totals[k];
                    for(int m=0;m<mark[k];++m) {
                        F value=totals[k]*sample[column++];
                        t[endpoint++]=last-value;
                        last=value;
                    }
                    t[endpoint++]=last;
                }
""" + code[b:]
    path = temp / "fiber.cpp"
    exe = temp / "fiber"
    path.write_text(source + code)
    subprocess.run(["g++", "-O3", "-std=c++17", str(path), "-o", str(exe)], check=True)
    return exe, sha256(path.read_bytes()).hexdigest()


def field(q):
    return int(q.numerator) * pow(int(q.denominator), -1, P) % P


def square(E, row):
    stars = []
    G = Q(0)
    for c in row["centers"]:
        edges = [j for j, e in enumerate(E) if c in e]
        edges.sort(key=lambda j: (sum(E[j]) - c) not in row["common"])
        T = [Q(j + 1) for j in edges]
        D = sum(i * k for i, k in combinations(T, 2))
        a, b, g = [t / D for t in T]
        G += g
        stars.append((edges, a, b))
    roots = [s * a * b / (a + b) + q for (_, a, b), s, q in zip(stars, [-1, 1], [0, G])]

    def lengths(z):
        result = {}
        for (edges, a, b), c in zip(stars, [z, G - z]):
            d = a * b + (a + b) * c
            result.update(dict(zip(edges, (a / d, b / d, c / d))))
        return result

    return roots, [G * j / 26 for j in range(1, 26)], lengths


def paired(row):
    a, D, p, q, e, u, v, h, i, _ = map(Q, row["test_parameters"])
    b = D / a
    c = b * (a - p) / (p - b)
    d = a * (b - q) / (q - a)
    f = v * (e - u) / (e - v)
    g = u * (e - v) / (e - u)

    def lengths(z):
        A = adjacent7.pair(c, d, z, a, b)[0]
        B = adjacent7.pair(h - z, i - D / z, e, f, g)[0]
        return dict(zip(row["order"], A + B))

    return (
        list(map(Q, row["quartic_roots"])),
        [Q(3) + Q(j, 24) for j in range(1, 48)],
        lengths,
    )


def frames(raw, core_id, edges, grids, settings):
    data = [
        [" ".join([str(len(g))] + [str(field(x)) for row in g for x in row])]
        for g in grids
    ]
    ids = set()
    for j, g, m, D, W in raw:
        if g != core_id:
            continue
        assert j not in ids
        ids.add(j)
        k = 0 if max(m) == 1 else 1 if m.index(2) < m.index(1) else 2
        _, full = soft.census.expanded_graph(edges, [1 + x for x in m], 10)
        _, C, f = soft.frame(full)
        data[k].append(
            " ".join(map(str, [g, j, D, *m] + sum(C + f + W, []))) + " " + settings
        )
    return ids, [("\n".join(r) + "\n").encode() for r in data if len(r) > 1]


def test(g, edges, row, raw, grids, exe, source, cache):
    roots, points, chart = square(edges, row) if g < 57 else paired(row)
    lengths = [{j: Q(j + 1) for j in range(15)} | chart(x) for x in points]
    assert all(min(r.values()) > 0 for r in lengths)
    settings = (
        str(len(points))
        + " "
        + " ".join(str(field(r[j])) for r in lengths for j in range(15))
    )
    ids, streams = frames(raw, g, edges, grids, settings)
    count = len(ids)
    digest = sha256(source.encode() + b"".join(streams)).hexdigest()
    path = cache / f"{g}-{digest}" if cache else None
    if path and path.exists():
        out = path.read_bytes()
    else:
        out = b"".join(subprocess.check_output([exe], input=s) for s in streams)
    totals = [0] * (3 * len(points))
    for line in out.splitlines():
        k, j, *values = map(int, line.split())
        assert k == g and len(values) == len(totals)
        ids.remove(j)
        totals = [(a + b) % P for a, b in zip(values, totals)]
    assert not ids
    # Basis of derivatives and allowed remainders.
    assert len(set(map(field, points))) == len(points)
    n = len(points) - 2
    paired_core = len(roots) == 4
    powers = [-1, 0, 1, 2] if paired_core else [0]
    terms = [(w, -j) for w in roots for j in range(1, 7)]
    if paired_core:
        terms.extend((Q(0), -j) for j in range(1, 10))
    terms.extend((Q(0), j) for j in range(12 - len(roots)))
    assert len(terms) + len(powers) == n
    A, B = [], []
    for k, x in enumerate(points):
        # Leading coefficient -1, positive on the interval of integration.
        F = -prod(x - w for w in roots)
        derivative = F * sum(1 / (x - w) for w in roots)
        basis = [
            F * m * (x - w) ** (m - 1) + derivative * (x - w) ** m / 2 for w, m in terms
        ]
        A.append(list(map(field, basis + [x**j for j in powers])))
        fac = field((x**4 if paired_core else 1) / F**2)
        B.append([v * fac % P for v in totals[3 * k : 3 * k + 3]])
    coeff = nmod_mat(A[:n], P).solve(nmod_mat(B[:n], P))
    assert nmod_mat(A, P) * coeff == nmod_mat(B, P)
    rows = [[int(a) for a in r] for r in coeff.tolist()[-len(powers) :]]
    if paired_core:
        tests = rows
    else:
        G = points[0] * 26
        endpoints = [[field((x - w) ** m) for w, m in terms] + [0] for x in [Q(0), G]]
        tests = rows + [
            [int(a) for a in r] for r in (nmod_mat(endpoints, P) * coeff).tolist()
        ]
    active = 2 + (g == 53)
    assert coeff.rank() == nmod_mat(tests, P).rank() == active
    assert all(all(r[:active]) and not any(r[active:]) for r in rows)
    if path and not path.exists():
        path.write_bytes(out)
    return dict(
        placements=count,
        settings=len(points),
        sha256=sha256(out).hexdigest(),
        rank=coeff.rank(),
        residual_rank=nmod_mat(rows, P).rank(),
        tested_rank=nmod_mat(tests, P).rank(),
        matrix=tests,
    )


def endpoint_motion():
    H, M, A, t, i, z = sp.symbols("H M A t i z")
    X = 1 + (A - M) * (t - M) / (M * (H - M))
    v = i * (X - 1)
    D = i * M * X
    h = A * t / (M * X)
    u = H - h
    assert sp.cancel(D / (i + v) - M) == 0
    assert sp.cancel((h - z) * (i * z - D) - u * v * z + i * (z - A) * (z - t)) == 0


def main(folder, cache):
    if cache:
        cache.mkdir(exist_ok=True)
    stream = folder.read_bytes()
    assert (
        sha256(stream).hexdigest()
        == json.loads((here / "fold.json").read_text())["outputs_sha256"]
    )
    raw = [
        r for line in stream.splitlines() if isinstance((r := json.loads(line)), list)
    ]
    grid = fold.ordered()
    grids = [core.nodes()[0], grid, [(z, x, y, w) for x, y, z, w in grid]]
    data = json.loads((here / "adjacent7.json").read_text())
    records = {}
    with TemporaryDirectory() as tmp:
        exe, source = evaluator(Path(tmp))
        graphs = {
            r["core"]: tuple((a[0], a[-1]) for a in r["chains"])
            for r in soft.load("graphs_10")
        }
        for key, row in data["cores"].items():
            g = int(key)
            print("checking", g, file=sys.stderr, flush=True)
            records[g] = test(
                g, graphs[g], row | data["paired"], raw, grids, exe, source, cache
            )
    endpoint_motion()
    assert sum(t["placements"] for t in records.values()) == 358
    assert sum(t["tested_rank"] for t in records.values()) == 13
    print(json.dumps(dict(modulus=P, cores=records), indent=2))


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("stream", type=Path)
    parser.add_argument("--cache", type=Path)
    args = parser.parse_args()
    main(args.stream, args.cache)
