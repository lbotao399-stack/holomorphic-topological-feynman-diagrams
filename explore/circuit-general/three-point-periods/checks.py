"""Replay the three-point period reduction against independent integral data."""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path[:0] = [str(ROOT / "code"), str(HERE.parent / "cores")]
import cores
import gutil
import halfq
import odd_three_point as three


def bank(name, q):
    filename = name+"_q"+cores.qname(q)+".json"
    choices = [HERE.parent / "topological-completion/tables" / filename, Path(cores.TABLES) / filename]
    data = json.loads(next(p for p in choices if p.is_file()).read_text())
    for a, row in data["values"]:
        assert set(row) <= {"sqrtpi^4", "sqrtpi^8"}
        yield tuple(a), (F(row.get("sqrtpi^4", 0)), F(row.get("sqrtpi^8", 0)))


def archived_tables():
    total = 0
    for name in cores.FAMILIES:
        for q in (F(7,2), F(9,2), F(11,2)):
            rows = list(bank(name, q))
            for a, expected in rows:
                assert three.integrate(name, a, q) == expected, (name, q, a)
            total += len(rows)
            print(name, q, "archived period orbits", len(rows), flush=True)
    assert total == 5723


def marked_shifts(name):
    edges = cores.FAMILIES[name]
    autos = gutil.edge_automorphisms(edges)
    cotrees = [tuple(int(i in cotree) for i in range(9)) for cotree in gutil.cotrees(edges)]
    q = F(11,2)
    @lru_cache(maxsize=None)
    def canonical(a):
        return gutil.orbit_rep(a, autos)
    @lru_cache(maxsize=None)
    def value(a):
        return three.integrate(name, a, q+1)
    rows = 0
    for base, expected in bank(name, q):
        rows += 1
        full = [F(0), F(0)]
        marked = [[F(0), F(0)] for _ in base]
        for indicator in cotrees:
            raised = value(canonical(tuple(x+y for x,y in zip(base, indicator))))
            for k, v in enumerate(raised):
                full[k] += v
                for e, selected in enumerate(indicator):
                    if selected:
                        marked[e][k] += v
        assert tuple(full) == expected
        assert all(q*marked[e][k] == a*expected[k] for e,a in enumerate(base) for k in range(2))
    print(name, "pole 13/2", value.cache_info().currsize, "raised orbits;",
          rows, "dimension identities and", rows*len(edges), "marked equations", flush=True)


def tetrahedron():
    from htk.bulk_kernels import _BulkPeriodWorker
    edges = ((0,1), (0,2), (0,3), (1,2), (2,3), (1,3))
    q = F(7,2)
    checks = 0
    for pos in range(6):
        for a in gutil.compositions(11, 6, 1, 3):
            powers = tuple(x-F(1,2) if i == pos else x for i,x in enumerate(a))
            if gutil.convergent(edges, powers, q):
                result = three.tetrahedron(powers[:3], powers[3:], q)
                cut = halfq.wheel_value(powers[:3], powers[3:], q)
                assert cut == {(("sqrtpi", 2+4*i),): v for i,v in enumerate(result) if v}
                checks += 1
                break
    assert checks == 6
    parallel = edges + ((0,1),)
    q = F(5,2)
    powers = next(a for a in gutil.compositions(10,7,1,2) if gutil.convergent(parallel,a,q))
    reference = cores.period(parallel, powers, q)
    worker = _BulkPeriodWorker(60)
    try:
        value, stats = worker.integrate(parallel, str(q), {powers: 1})
    finally:
        worker.close()
    assert value == {cores.enc(k): v for k,v in reference.items()} and stats["three_point_periods"] == 1
    print("tetrahedron, six exceptional edge placements and a parallel-edge worker integral checked by cuts", flush=True)


def higher_loops():
    from htk.bulk_kernels import _BulkPeriodWorker
    q = F(5,2)
    for m, controls in ((4, [((3,0,0), (F(8,9), 0)), ((1,1,1), (F(80,3), F(-8,3)))]),
                        (5, [((4,1,0), (F(40,27), 0)), ((2,2,1), (F(320,9), F(-32,9)))])):
        edges = tuple((i,j+3) for i in range(3) for j in range(m))
        total = []
        for counts, expected in controls:
            stars = [tuple(1+(i == index) for i in range(3)) for index, count in enumerate(counts)
                     for _ in range(count)]
            stars += [(1,1,1)]*(m-len(stars))
            assert three.three_terminal(stars, (0,0,0), q) == expected
            powers = tuple(row[i] for i in range(3) for row in stars)
            total.append((powers, expected))
        worker = _BulkPeriodWorker(60)
        try:
            value, stats = worker.integrate(edges[::-1], str(q), {a[::-1]: 1 for a,_ in total})
        finally:
            worker.close()
        expected = [sum(x[i] for _,x in total) for i in range(2)]
        assert stats["three_point_periods"] == 2
        assert value == {"sqrtpi^%d" % (2*m-2+4*i): v for i,v in enumerate(expected) if v}
        print("K3,%d" % m, "two independent simplex integrals and reordered worker sum", expected, flush=True)
        powers, target = total[-1]
        raised = [F(0), F(0)]
        cotrees = gutil.cotrees(edges)
        for cotree in cotrees:
            a = [k+(i in cotree) for i,k in enumerate(powers)]
            vals = three.three_terminal(list(zip(a[:m], a[m:2*m], a[2*m:])), (0,0,0), q+1)
            for i,v in enumerate(vals):
                raised[i] += v
        assert tuple(raised) == target
        print("K3,%d" % m, len(cotrees), "cotree lifts of the simplex integral", flush=True)

    # Two added terminal edges give a distinct six-loop topology.
    m = 3
    edges = tuple((i,3+j) for i in range(3) for j in range(m)) + ((0,1), (1,2))
    cotrees = gutil.cotrees(edges)
    accepted = 0
    for doubled in combinations(range(11), 4):
        a = [1+(i in doubled) for i in range(11)]
        def run(powers, pole):
            return three.three_terminal(list(zip(powers[:3], powers[3:6], powers[6:9])),
                                        (powers[9], 0, powers[10]), pole)
        allowed = gutil.convergent(edges, a, q)
        try:
            value = run(a, q)
        except ValueError:
            assert not allowed
            continue
        assert allowed
        if not accepted:
            raised = [run([k+(i in cotree) for i,k in enumerate(a)], q+1) for cotree in cotrees]
            assert tuple(map(sum, zip(*raised))) == value
        accepted += 1
    print("two direct terminal edges", accepted, "convergent inputs of 330;", len(cotrees),
          "cotree lifts checked on one input", flush=True)


def physical():
    from htk.bulk_kernels import evaluate_bulk
    from htk.graph import Graph
    for name, source, target in (("prism", (1,2,3,4,5), (F(40085980609,4365900), F(-309454351,332640))),
                                 ("K33", (1,-1,0,1,0), (F(474427,1091475), F(-2927,66528)))):
        graph = Graph(6, list(cores.FAMILIES[name]))
        lam = [[x] for x in source]
        first = evaluate_bulk(graph, lam, H=1, T=1, word=((1,0),))
        divergence = Counter()
        orbits = []
        for e, edge in enumerate(graph.edges):
            if 0 not in edge:
                continue
            word = ((e,0), (1,0))
            # Two different constructions of the original Gaussian numerator.
            method = "pfaffian" if e == 0 else "gaussian_minor"
            current = evaluate_bulk(graph, lam, H=1, T=1, word=word,
                                    polynomial_options={"method": method}, period_timeout=300)
            if e == 0:
                assert dict(current.coefficients) == {"sqrtpi^%d" % (4+4*i): v for i,v in enumerate(target)}
            orbits.append(current.evidence["three_point_periods"])
            for label, v in current.coefficients.items():
                divergence[label] += (1 if edge[0] == 0 else -1)*v
        assert dict(divergence) == {k: source[0]*v for k,v in first.coefficients.items()}
        print(name, "three original second currents", orbits, "mixed value", target,
              "divergence equals independent first-current polynomial", flush=True)


if __name__ == "__main__":
    archived_tables()
    tetrahedron()
    higher_loops()
    for family in cores.FAMILIES:
        marked_shifts(family)
    physical()
