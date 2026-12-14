"""Cartan derivatives at all fifty labelled four-loop representatives."""

from argparse import ArgumentParser
from collections import defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, permutations
from math import prod
from pathlib import Path
import json, sys, subprocess, tempfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "quadratic"))
import calculate as q
import primitive
from reconstruct_marked import unintegrated_density

P = ((0, 0), (1, 0), (0, 1), (-1, -1))


def modes(i, red):
    # Stationary source X,Y,Z in the three remaining slots, in natural order.
    # Every different assignment is obtained by a unimodular linear map.
    edges = [e for c in red.chains for e in zip(c, c[1:])]
    entries = q.colors[i]
    placements = [("bare", (), entries["bare"])]
    for vertex in range(10):
        coeff = q.ribbon.colour_weight(10, edges, list(range(6, 10)), {vertex: "d"})
        rows = [
            dict(trace=w, rank_coefficients=r.items())
            for w, r in coeff.items()
            if all(len(t) > 1 for t in w)
        ]
        placements.append(("one", (vertex,), rows))
    placements.extend(
        ("square", (t["vertex"],) * 2, t["tensor"]) for t in entries["one_order_two"]
    )
    placements.extend(
        ("pair", tuple(t["vertices"]), t["tensor"]) for t in entries["two_order_one"]
    )
    assert len(placements) == 66
    data = defaultdict(lambda: defaultdict(lambda: [0] * 55))
    for p in permutations(range(4)):
        H = p.index(0)
        slots = tuple(j for j in range(4) if j != H)
        sign = q.parity(p)
        for kind, letters, rows in placements:
            if H + 6 in letters:
                continue
            mark = q.PAIRS.index(tuple(sorted(letters + (H + 6,) * (2 - len(letters)))))
            for row in rows:
                label = q.ribbon.canon_tau([tuple(p[j] for j in c) for c in row["trace"]])
                if label == ((0, 1, 2, 3),):
                    axis = slots.index(p.index(1))
                    coef = 1
                    det = "cyclic"
                elif label == ((0, 1), (2, 3)):
                    axis = slots.index(p.index(2))
                    coef = -1
                    det = "double"
                else:
                    continue
                # minus d/depsilon. Signed area powers transform with parity.
                scale = -sign * coef * q.parity(tuple(p[j] for j in slots)) ** len(letters)
                for rank, c in row["rank_coefficients"]:
                    assert int(c) == c
                    key = (det, kind, rank)
                    for u in range(2):
                        data[H, u][key][mark] += scale * P[axis + 1][u] * int(c)
    for (H, u), labels in sorted(data.items()):
        requests = sorted((k, w) for k, w in labels.items() if any(w))
        if requests:
            yield H, u, requests


def base(H):
    return P[1 : 1 + H] + P[:1] + P[1 + H :]


def vertical(red, sources, H, u):
    ext = list(sources)
    ext[H] = P[1 + u]
    rows = []
    for J in combinations(range(8), 4):
        if not red.minors[J]:
            continue
        group = [e for e in range(8) if e not in J]
        labels = group + [e for e, _, _ in red.interior]
        c = [0] * 16
        for A in combinations(range(8), 4):
            B = tuple(i for i in range(8) if i not in A)
            wt = prod(ext[k - 6][int(4 + i in B)] for i, (_, _, k) in enumerate(red.interior))
            if wt:
                wt *= red.minor([labels[i] for i in A]) * red.minor([labels[i] for i in B])
                c[sum(1 << i for i in B if i < 4)] += q.parity(A + B) * wt
        if any(c):
            rows.append(list(J) + group + [red.minors[J] * q.parity(list(J) + group)] + c)
    return rows


def pack(red, H, u, channels, header):
    sources = base(H)
    rows = vertical(red, sources, H, u)
    data = header + [str(len(rows))]
    for row in rows:
        data.extend(map(str, row))
    _, incoming = q.source_data(red, sources)
    incoming[6 + H] = [(-1, 0, [[int(a == b)] + [0] * 4 for b in range(2)]) for a in range(2)]
    for vertex in incoming:
        for e, sgn, offsets in vertex:
            data.extend(map(str, [e, sgn] + sum(offsets, [])))
    data.append(str(len(channels)))
    for _, w in channels:
        data.extend(map(str, w))
    return " ".join(data)


def reference(red, H, u, channels):
    sources = base(H)
    d = next(i for i in range(4) if sources[i] == P[-1])
    density = q.variables.constant(0)
    for shift, weight in ((-2, 1), (-1, -8), (1, 8), (2, -1)):
        changed = [list(x) for x in sources]
        changed[H][u] += shift
        changed[d][u] -= shift
        val, factor, U = unintegrated_density(red, q.POINT, changed)
        density += weight * val
    marks, U2 = q.mark_polynomials(red, sources, q.POINT)
    assert U == U2 and not marks[H + 6]
    marks[H + 6] = q.variables.constant(1)
    products = [marks[a] * marks[b] for a, b in q.PAIRS]
    for _, w in channels:
        value = sum((c * p for c, p in zip(w, products) if c), q.variables.constant(0))
        val = (
            red.integrate_polynomial(density * value)
            * factor
            * F(U) ** 7
            * q.SCALE
            / (12 * prod(q.POINT[e] for e, _, _ in red.interior))
        )
        assert val.denominator == 1
        yield val.numerator


def compute(index, exe, worker):
    red = q.Reduction(q.graphs[index])
    moments = q.moment_data(red)
    totals = defaultdict(lambda: defaultdict(int))
    dig = sha256()
    checks = 0
    plans = list(modes(index, red))
    for H, u, channels in plans:
        header = q.bare_pack(red, base(H)).split()[:127] + moments
        data = pack(red, H, u, channels, header)
        raw = subprocess.check_output([exe], input=data, text=True)
        dig.update(raw.encode())
        for (key, _), line, z in zip(
            channels, raw.splitlines(), reference(red, H, u, channels), strict=True
        ):
            terms = list(map(int, line.split()))
            assert len(terms) % 2 == 0
            poly = dict(zip(terms[::2], terms[1::2]))
            assert (
                len(poly) * 2 == len(terms)
                and sum(t * q.sample(i) for i, t in poly.items()) == z
            ), (key, H, u)
            checks += 1
            for i, t in poly.items():
                totals[key][i] += t
    group = tuple(q.symmetries(red))
    degrees = tuple(1 + len(g) for g in red.groups)
    norm = q.SCALE * q.graphs[index]["aut"]
    out = []
    for key, poly in sorted(totals.items()):
        grouped = defaultdict(int)
        for i, c in poly.items():
            if c:
                a = tuple(x + y for x, y in zip(degrees, q.powers(i)))
                grouped[q.canonical(group, a)] += c
        grouped = {a: F(c, norm) for a, c in sorted(grouped.items()) if c}
        if not grouped:
            continue
        if index >= 11:
            result, stats = primitive.integrate(red.core, grouped, worker)
        else:
            result, stats = worker.integrate(red.core, "15/2", grouped)
        assert set(result) <= {"sqrtpi^4", "sqrtpi^8"}
        out.append(
            [*key, len(grouped), *[str(result.get(s, "0")) for s in ("sqrtpi^4", "sqrtpi^8")]]
        )
    return dict(graph=index, modes=len(plans), checks=checks, digest=dig.hexdigest(), rows=out)


def generate(scratch, first, last):
    scratch.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory() as temp:
        exe = Path(temp) / "four"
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
            filename = scratch / f"four-{i}.json"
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
                    sum(r[3] for r in row["rows"]),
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


def assemble(record):
    """Keep the first-order cubic bN stripped at n=5."""
    total = defaultdict(F)
    for det, kind, d, terms, a, b in record["rows"]:
        if kind == "bare":
            weights = [(4, 0, 1)]
        elif kind == "one":
            weights = [(5, 0, 1)]
        elif kind == "pair":
            weights = [(6, 2, -F(1, 4))]
        else:
            assert kind == "square"
            weights = [(6, 0, -F(1, 2)), (6, 2, -F(3, 20))]
        for level, shift, w in weights:
            rank = d + shift
            assert (
                rank in range(0, level + 1, 2)
                if det == "cyclic"
                else rank in range(1, level + 1, 2)
            )
            for j, v in enumerate([a, b]):
                total[level, rank, j] += w * F(v)
    for j in range(2):
        assert total[6, 0, j] + total[6, 1, j] == 0
        assert total[4, 0, j] + total[4, 1, j] == 0
        assert total[5, 4, j] == total[4, 4, j]
    return total


def gather(records):
    from sympy import symbols, sympify, Rational

    N, t = symbols("N pi2")
    expect = json.loads((HERE / "cartan.json").read_text())
    base = HERE.parent / "planar/triangle"
    raw = list(map(F, json.loads((base / "periods.json").read_text())["total"]))
    second = list(map(F, json.loads((base / "periods2.json").read_text())["total"]))
    total = defaultdict(F)
    for i, row in enumerate(records):
        assert row["graph"] == i
        for key, v in assemble(row).items():
            total[key] += v
    assert len(records) == 50
    checks = sum(r["checks"] for r in records)
    orbits = sum(row[3] for r in records for row in r["rows"])

    def coeff(n, parity):
        return sympify(sum(
            Rational(v) * N**d * t**j
            for (m, d, j), v in total.items()
            if m == n and d % 2 == parity
        )).expand()

    remaining = []
    for n in range(4, 7):
        for p in (0, 1):
            expr = sympify(
                expect[str(n)]["higher_without_unknowns"][p].replace("^", "**"),
                locals={"N": N, "pi2": t},
            )
            diff = (expr - coeff(n, p)).expand()
            if n < 6:
                assert not diff, (n, p, diff)
            else:
                remaining.append(str(diff))
    for j in range(2):
        assert total[4, 4, j] == total[5, 4, j] == raw[j]
        assert total[6, 6, j] == -raw[j] / 8 - second[j] / 40
    return dict(
        graphs=records,
        checks=checks,
        weighted_scalar_orbits=orbits,
        four_loop={str(n): [str(coeff(n, p)) for p in (0, 1)] for n in range(4, 7)},
        six_loop_without_unknowns=remaining,
    )


def run(root, first, last):
    generate(root, first, last)
    if first == 0 and last == 49:
        tables = [json.loads((root / f"four-{i}.json").read_text()) for i in range(50)]
        print(json.dumps(gather(tables), indent=2, sort_keys=True))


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
