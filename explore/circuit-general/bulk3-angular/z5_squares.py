"""Two-forest resistance derivative and one direct dipole square."""

from argparse import ArgumentParser
from collections import defaultdict
from itertools import combinations
from math import factorial, prod, lcm
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run
import json, sys

from z5_first import (
    ChainCurrentPeriods,
    ROWS,
    SparseEngine,
    digest,
    multiply,
    report,
    save,
    select,
)
from direct import target_record
from transport import power_sum, beta
from collections import Counter
from operator import itemgetter
from flint import fmpq


class Stream:
    """The first star need only read the input dictionary once."""

    def __init__(self, poly):
        self.poly = poly

    def items(self):
        for j in range(len(self.poly)):
            yield bytes(
                int(x) + 1 for x in self.poly.monomial(j)
            ), self.poly.coefficient(j)

    def __len__(self):
        return len(self.poly)


def star(edges, values, v, q, steps):
    """Process each outside monomial through its triangle and parallel pair at once."""
    tri = tuple(i for i, e in enumerate(edges) if v in e)
    assert len(tri) == 3
    other = tuple(i for i in range(len(edges)) if i not in tri)
    adjacent = [sum(edges[i]) - v for i in tri]
    sides = tuple(tuple(sorted(e)) for e in combinations(adjacent, 2))
    outside = itemgetter(*other)
    E = outside(edges) + sides
    (repeated,) = set(e for e in E if E.count(e) == 2)
    i, j = (k for k, e in enumerate(E) if e == repeated)
    keep = itemgetter(*(k for k, e in enumerate(E) if e != repeated))
    local = itemgetter(*tri)
    grouped = defaultdict(dict)
    totals = Counter()
    size = len(values)
    for p, z in values.items():
        a, b, c = local(p)
        grouped[bytes(outside(p))][a + b, a + c, b + c] = z
        totals[q - a - b - c] += 1
    groups = len(grouped)
    if isinstance(values, dict):
        values.clear()
    out = {}
    count = 0
    while grouped:
        x, rows = grouped.popitem()
        n = q - sum(next(iter(rows))) // 2
        for h, z in power_sum(rows, n).items():
            assert min(h) > 0 and max(h) < q
            p = x + bytes(h)
            a, b = p[i], p[j]
            assert 0 < a + b - q < q
            key = bytes(keep(p) + (a + b - q,))
            out[key] = out.get(key, 0) + z * beta(q - a, q - b)
            count += 1
    out = {t: z for t, z in out.items() if z}
    steps.append(
        dict(
            vertex=v,
            input=size,
            groups=groups,
            triangle=count,
            perimeter_exponents={str(i): totals[i] for i in sorted(totals)},
            merged=len(out),
        )
    )
    return keep(E) + (repeated,), out


def reduce(obj, route, poly, q):
    edges = tuple(tuple(sorted(e)) for e in obj._core)
    steps = []
    weights = Stream(poly)
    for v in route["centers"]:
        edges, weights = star(edges, weights, v, q, steps)
    assert tuple(sorted(edges)) == route["edges"]
    order = tuple(edges.index(e) for e in route["edges"])
    denominator = lcm(*(int(v.q) for v in weights.values()))

    def terms():
        for powers, v in weights.items():
            c, r = divmod(int(v.p) * denominator, int(v.q))
            assert not r
            yield tuple(powers[j] for j in order), c

    rec = target_record(route, q, terms(), denominator)
    rec["terms"].sort()
    return rec, steps


def record(path, data):
    if path.exists():
        assert json.loads(path.read_bytes()) == json.loads(json.dumps(data))
    else:
        save(path, data)


def slack(edges, target, powers):
    """Worst bare degree slack on the bridgeless proper subsets using target."""

    def loop(T):
        vertices = list(range(8))
        h = 0
        for j in T:
            a, b = edges[j]
            if vertices[a] == vertices[b]:
                h += 1
            else:
                vertices = [vertices[a] if x == vertices[b] else x for x in vertices]
        return h

    stats = []
    for i in range(1, len(edges)):
        for T in combinations(range(len(edges)), i):
            if target not in T:
                continue
            h = loop(T)
            if any(h == loop(set(T) - {u}) for u in T):
                continue
            z = min(sum(v[j] for j in T) for v in powers)
            stats.append(z - 8 * h)
    assert min(stats) >= 2
    return dict(subsets=len(stats), minimum=min(stats))


def forest(rows):
    E = rows["edges"]
    for T in combinations(range(16), 10):
        C = list(range(12))
        for t in T:
            a, b = E[t]
            if C[a] == C[b]:
                break
            C = [C[a] if w == C[b] else w for w in C]
        else:
            b = tuple(int(C[k] == C[11]) - 1 for k in [8, 9, 10])
            if any(b):
                yield tuple(i for i in range(16) if i not in T), b


def prepare(index, folder):
    ref, route = select(index)
    obj = SparseEngine(ROWS[index], tree=tuple(ref["tree"]))
    chain = ChainCurrentPeriods(obj)
    C = obj._chains
    assert {int(v[15]) for v, c in obj._bare.terms()} == {4}
    target = next(i for i, r in enumerate(C) if 15 in r.edges)
    mapping = {e: j for j, r in enumerate(C) for e in r.edges}
    F = defaultdict(list)
    for T, b in forest(ROWS[index]):
        u = tuple(e for e in T if len(C[mapping[e]].edges) > 1)
        n = [0] * len(C)
        n[target] = -1
        for e in T:
            n[mapping[e]] += 1
        F[u].append((tuple(n), b))
    report("fibres", len(F), sum(map(len, F.values())))
    bare = []
    for v, c in obj._bare.terms():
        v = tuple(map(int, v))
        alpha = tuple(sum(v[e] + 1 for e in r.edges) for r in C)
        weight = fmpq(
            c * prod(factorial(i) for i in v), prod(factorial(j - 1) for j in alpha)
        )
        bare.append((v, alpha, weight))
    bounds = slack(obj._core, target, {a for v, a, w in bare})
    changes = {}
    for u in F:
        a = [0] * len(C)
        a[target] = -1
        for e in u:
            a[mapping[e]] += 1
        Q = defaultdict(fmpq)
        for v, alpha, w in bare:
            top = prod(v[e] + 1 for e in u if e != 15)
            bot = prod(alpha[j] + k for j in range(len(a)) for k in range(a[j]))
            if 15 not in u:
                bot *= 4
                if a[target] == -1:
                    top *= alpha[target] - 1
            y = tuple(z - 1 + a[j] for j, z in enumerate(alpha))
            Q[y] += w * fmpq(top, bot)
        changes[u] = chain.context.from_dict(dict(Q))
    report("adjusted", len(changes))
    # use basis e0 and sink of marked edge to complement direct direction
    A, B = ROWS[index]["edges"][15]
    A -= 8
    B -= 8
    basis = [i for i in range(3) if i != A]
    for r, t in [(basis[0], basis[0]), tuple(basis), (basis[1], basis[1])]:
        acc = chain.context.constant(0)
        for u, rows in F.items():
            V = defaultdict(int)
            for n, b in rows:
                v = list(n)
                for j, e in enumerate(C):
                    if len(e.edges) > 1:
                        v[j] = 0
                V[tuple(v)] += b[r] * b[t]
            acc += (
                chain.context.from_dict(dict(V))
                * changes[u]
                * fmpq(4 if 15 in u else -4, 9)
            )
        report(r, t, len(acc))
        rec, steps = reduce(obj, route, acc, 9)
        report(r, t, len(rec["terms"]))
        meta = dict(
            slot=f"{r}{t}",
            steps=steps,
            scalar_terms=len(rec["terms"]),
            scalar_sha256=digest(rec),
        )
        record(folder / f"{r}{t}.scalar.json", rec)
        record(folder / f"{r}{t}.meta.json", meta)
    record(
        folder / "forest.json",
        dict(forests=sum(map(len, F.values())), groups=len(F), cut=bounds),
    )


def special(folder):
    ref, route = select(82)
    obj = SparseEngine(ROWS[82], tree=tuple(ref["tree"]))
    chain = ChainCurrentPeriods(obj)
    chain.prepare()
    assert {int(v[15]) for v, c in obj._bare.terms()} == {4}
    assert tuple(obj._chains[8].edges) == (9, 15, 13)
    p = sum(
        obj.C[k][1] * obj.C[l][15] * chain.adjugate[k][l]
        for k in range(5)
        for l in range(5)
    )
    q = (
        chain.context.from_dict(
            {
                tuple(map(int, u)): c * fmpq(30, int(u[8] + 1) * int(u[8] + 2))
                for u, c in chain.base.terms()
            }
        )
        * chain.context.gens()[8] ** 2
        * p**2
    )
    rec, steps = reduce(obj, route, q, 10)
    record(folder / "1.scalar.json", rec)
    record(folder / "1.steps.json", steps)


def evaluate(folder, slot):
    rec = json.loads((folder / f"{slot}.scalar.json").read_bytes())
    q = 10 if slot == "1" else 9
    meta = {} if q == 10 else json.loads((folder / f"{slot}.meta.json").read_bytes())
    assert rec["q"] == q
    if q == 9:
        assert meta["scalar_sha256"] == digest(rec)
    groups = multiply.aggregate(rec)
    report(slot, "groups", len(groups))
    plane = list(multiply.rows(*multiply.sum_products(q, groups, rec["denominator"])))
    record(folder / f"{slot}.plane.json", plane)
    report(slot, "plane", len(plane))
    if q == 9:
        (folder / f"{slot}.plane.sha256").write_text(digest(plane))
        meta.update(plane_rows=len(plane), plane_sha256=digest(sorted(plane)))
    from z5_split import reduced
    from integrate_z5 import integrate

    meta["channels"] = integrate(reduced(plane), receipt=meta)
    assert meta["diagonal_terms"] == 0
    report(slot, meta["channels"])
    record(folder / f"{slot}.done.json", meta)


def main(index, archive, worker, resume):
    folder = archive / f"htfsq{index}"
    folder.mkdir(exist_ok=True, parents=True)
    extra = archive / "htf82sq"
    if index == 82:
        extra.mkdir(exist_ok=True, parents=True)
    if worker:
        if worker == "scalar":
            prepare(index, folder)
        elif worker == "special":
            special(extra)
        else:
            evaluate(extra if worker == "1" else folder, worker)
        return

    def call(key):
        run(
            [
                sys.executable,
                "-B",
                __file__,
                str(index),
                "--archive",
                str(archive),
                "--worker",
                key,
            ],
            check=True,
        )

    call("scalar")
    slots = ["00", "01", "11"] if index in (76, 90) else ["00", "02", "22"]
    if index == 82:
        call("special")
        slots.append("1")
    entries = []
    for slot in slots:
        f = extra if slot == "1" else folder
        path = f / f"{slot}.done.json"
        if not resume or not path.exists():
            call(slot)
        value = json.loads(path.read_bytes())
        plane = json.loads((f / f"{slot}.plane.json").read_bytes())
        rec = json.loads((f / f"{slot}.scalar.json").read_bytes())
        if slot == "1":
            steps = json.loads((f / "1.steps.json").read_bytes())
            value = dict(
                slot=slot,
                steps=steps,
                scalar_terms=len(rec["terms"]),
                scalar_sha256=digest(rec),
                plane_rows=len(plane),
                plane_sha256=digest(sorted(plane)),
                **value,
            )
        assert value["scalar_sha256"] == digest(rec)
        assert value["plane_sha256"] == digest(sorted(plane))
        assert value["diagonal_terms"] == 0
        entries.append(dict(q=rec["q"], **value))
    print(
        json.dumps(
            dict(
                index=index,
                **json.loads((folder / "forest.json").read_bytes()),
                integrals=entries,
            ),
            indent=1,
        )
    )


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("index", type=int, choices=[76, 82, 90, 95, 96, 127, 144])
    p.add_argument("--archive", type=Path)
    p.add_argument("--worker", help="one scalar reduction or a plane slot")
    p.add_argument(
        "--resume",
        action="store_true",
        help="reuse completed plane slots after checking both digests",
    )
    args = p.parse_args()
    with TemporaryDirectory() as tmp:
        main(args.index, args.archive or Path(tmp), args.worker, args.resume)
