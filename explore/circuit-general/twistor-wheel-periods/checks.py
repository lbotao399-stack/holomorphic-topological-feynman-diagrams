"""Replay the tree averages, projective signs, wheel reductions and exact small integrals."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
import json
from pathlib import Path
import sys
import numpy as np

from tree_formula import TreeFormula
from wheel_terms import WheelReduction
from htk import kernel_exact
from htk.bulk_kernels import evaluate_bulk
from htk.graph import Graph, polygon, theta
from htk.core_sector_periods import _cycle_count

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"fiveloop/source_rank"))
from check import input_cases


def compare_file(name, value, write, lines=False):
    path = HERE/name
    if write:
        data = (("\n".join(map(json.dumps, value))+"\n") if lines
                else (json.dumps(value, indent=2)+"\n"))
        path.write_text(data)
    else:
        stored = (list(map(json.loads, path.read_text().splitlines()))
                  if lines else json.loads(path.read_text()))
        if stored != value:
            raise ArithmeticError(f"Rebuilt values differ in {name}.")


def small_checks():
    # Direct SP Jacobian/Dirichlet and original-edge Schwinger polynomial controls.
    tetrahedron = Graph(5, [(0,4), (4,1)] + [e for e in combinations(range(4), 2) if e != (0,1)])
    cases = [
        ("box", polygon(4), [[1,2,0], [-1,0,3], [0,1,2]]),
        ("theta", theta(1,2,2)[0], [[1,0], [0,1], [1,3]]),
        ("K4 with one subdivided edge", tetrahedron, [[1,2], [-2,3], [2,1], [-1,0]]),
    ]
    out = []
    for number, (name, graph, sources) in enumerate(cases):
        formula = TreeFormula(graph, sources)
        times = [Fraction(j+2,j+1) for j in range(graph.ne)]
        checked = formula.check_point(times)
        reduction = WheelReduction(graph.edges)
        raw = formula.coefficients()
        cuts = [(cols, _cycle_count(graph, cols))
                for size in range(1, graph.ne)
                for cols in combinations(range(graph.ne), size)]
        results = []
        for word in ((), ((0,0),), ((0,0),(1,1)), ((0,0),(0,0),(1,1))):
            terms = raw if not word else formula.insert(raw, word)
            computed = reduction.integrate(terms.items(), graph.ne + len(word))
            if number < 2:
                direct = kernel_exact(graph, sources, powers=dict(Counter(word)))
                expected = {0: direct} if direct else {}
            else:
                direct = evaluate_bulk(graph, sources, word=word, route="periods")
                expected = {0 if k == "1" else int(k[1:]): v for k, v in direct.coefficients.items()}
            if computed != expected:
                raise ArithmeticError(f"The independent integral differs on {name}, {word}.")
            powers = np.asarray(list(terms), dtype=int)
            q = graph.ne + len(word)
            slack = min(int(powers[:,cols].sum(axis=1).min())-q*rank
                        for cols,rank in cuts)
            if slack < 1:
                raise ArithmeticError("A nonzero tree minor produced a divergent scalar power.")
            results.append({"word": list(map(list, word)), "scalar_monomials": len(terms),
                            "proper_edge_sets": len(cuts), "least_integer_cut_slack": slack,
                            "coefficients": {str(w): str(c) for w,c in computed.items()}})
        out.append({"graph": name, "trees": len(formula.flows), "density": str(checked), "integrals": results})
    # The three-dimensional tetrahedron subdivision has a known nine-variable polynomial chart.
    edges = [(0,4),(0,7),(1,2),(1,4),(1,5),(2,3),(2,6),(3,4),(5,6),(5,7)]
    graph = Graph(8, edges)
    sources = [[0,0,0] for _ in range(7)]
    sources[0], sources[3], sources[6] = [1,0,0], [0,1,0], [0,0,1]
    f = TreeFormula(graph, sources)
    density = f.check_point(range(1, graph.ne+1))
    out.append({"graph": "three-dimensional K4 subdivision", "trees": len(f.flows),
                "density": str(density)})
    return out


def census_checks():
    original = json.loads((HERE.parent/"fiveloop/enum_d3.json").read_text())["twistor"]
    rows = original["tree"] + original["unicyclic"]
    probes = {r["index"]: r for r in map(json.loads,
              (HERE.parent/"fiveloop/source_rank/density_certificates.jsonl").read_text().splitlines())
              if r["family"] == "twistor"}
    results = []
    for family, i, graph, sources in input_cases():
        if family != "twistor":
            continue
        f = TreeFormula(graph, sources)
        reduction = WheelReduction(graph.edges)
        probe = probes[i]
        density = f.check_point(probe.get("times", list(range(1, graph.ne+1))))
        if density != Fraction(probe.get("density", 0)) or reduction.core != rows[i]["core"]:
            raise ArithmeticError(f"Five-loop graph {i} fails the original density or scalar core check.")
        results.append({"index": i, "core": reduction.core, "trees": len(f.flows), "density": str(density)})
    if len(results) != 555 or Counter(r["core"] for r in results) != {
            "SP": 85, "K4": 159, "W4": 191, "W5": 120}:
        raise ArithmeticError("Incomplete five-loop twistor census.")
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--census", action="store_true", help="verify all 555 original rooted inputs")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if args.census:
        records = census_checks()
        compare_file("census.jsonl", records, args.write, lines=True)
        print(f"{len(records)} full tree averages and signed Jacobians; wheel counts 85, 159, 191, 120.")
    else:
        compare_file("controls.json", small_checks(), args.write)
        print("Twelve complete integrals through third current order and four original densities agree.")
