"""Classify the original fixed-source densities on C^2 and in the twistor BF census."""

from argparse import ArgumentParser
from fractions import Fraction
from itertools import combinations
from math import gcd
from pathlib import Path
import json
import random
import sys

import networkx as nx
from flint import fmpq_mat, fmpz_mat

HERE = Path(__file__).resolve().parent
FIVE_LOOP = HERE.parent
ROOT = FIVE_LOOP.parents[2]
sys.path[:0] = [str(ROOT / "code"), str(FIVE_LOOP.parent / "atlas")]

from graphs_enum import admissible
from htk import brute
from htk.graph import from_networkx
from htk.treeflow import tree_flow


def input_cases():
    historical = {}
    for name in ("run_d2.jsonl", "run_d2_w2.jsonl"):
        for line in (FIVE_LOOP / name).read_text().splitlines():
            row = json.loads(line)
            historical["D2", row["index"]] = row
    for line in (FIVE_LOOP / "d3_sp_twistor.jsonl").read_text().splitlines():
        row = json.loads(line)
        historical["twistor", row["idx"]] = row

    cases = []
    for index, network in enumerate(admissible(2, 5)):
        graph, _ = from_networkx(network)
        rng = random.Random(1000 + index)
        sources = [[rng.randint(-3, 3) for _ in range(2)] for _ in range(graph.nv - 1)]
        cases.append(("D2", index, graph, sources))
    census = json.loads((FIVE_LOOP / "enum_d3.json").read_text())["twistor"]
    for index, row in enumerate(census["tree"] + census["unicyclic"]):
        graph, labels = from_networkx(nx.Graph(map(tuple, row["edges"])), root=row["O"])
        rng = random.Random(1000 * index + 7)
        supported = {labels[v]: [rng.randint(-3, 3) for _ in range(3)]
                     for v in row["S0"] if v != row["O"]}
        sources = [supported.get(v, [0, 0, 0]) for v in range(graph.nv - 1)]
        cases.append(("twistor", index, graph, sources))

    keys = {(family, index) for family, index, _, _ in cases}
    if len(cases) != 625 or len(keys) != len(cases) or historical.keys() - keys:
        raise ArithmeticError("Census coverage changed.")
    for family, index, graph, sources in cases:
        row = historical.get((family, index))
        if row and (row["edges"] != list(map(list, graph.edges)) or row["sources"] != sources):
            raise ArithmeticError(f"Historical graph or source mismatch for {family} {index}.")
    return cases


def time_shift(cycles, flow):
    n = cycles.nrows()
    m = cycles.ncols()
    equations = [[int(cycles[i, e] * cycles[j, e]) for e in range(m)]
                 for i in range(n) for j in range(i + 1)]
    equations += [[int(cycles[i, e] * flow[e, j]) for e in range(m)]
                  for i in range(n) for j in range(flow.ncols())]
    basis, nullity = fmpz_mat(equations).nullspace()
    if not nullity:
        return None
    col = [int(basis[e, 0]) for e in range(m)]
    scale = gcd(*col) * (1 if next(x for x in col if x) > 0 else -1)
    shift = [x // scale for x in col]
    if any(sum(a * b for a, b in zip(row, shift)) for row in equations):
        raise ArithmeticError("The proposed resistance shift changes the circuit equations.")
    return shift


def two_path_relation(graph, sources, cycles, flow):
    if flow.ncols() != 3:
        return None
    full_sources = sources + [[-sum(v[j] for v in sources) for j in range(3)]]
    neighbors = [[] for _ in range(graph.nv)]
    oriented = {}
    for e, (u, v) in enumerate(graph.edges):
        neighbors[u].append(v)
        neighbors[v].append(u)
        oriented[u, v] = (e, 1)
        oriented[v, u] = (e, -1)

    for v, w in combinations(range(graph.nv), 2):
        if len(neighbors[v]) != 2 or sorted(neighbors[v]) != sorted(neighbors[w]):
            continue
        normal = full_sources[v]
        if not any(normal) or fmpq_mat([normal, full_sources[w]]).rank() != 1:
            continue
        p, q = sorted(neighbors[v])
        rng = random.Random(271)
        loops = [[rng.randrange(1, 201) for _ in range(3)] for _ in range(graph.loops)]
        currents = flow + cycles.transpose() * fmpq_mat(loops)
        rows = []
        for vertex in (v, w):
            edge, sign = oriented[p, vertex]
            rows.append([int(sign * currents[edge, j]) for j in range(3)])
        determinant = int(fmpz_mat(rows + [normal]).det())
        if determinant:
            return {"paths": [[p, v, q], [p, w, q]], "test_loop_currents": loops,
                    "unrestricted_conserved_currents": rows, "test_determinant": determinant}
    return None


def density(graph, cycles, flow, times):
    n, m = cycles.nrows(), cycles.ncols()
    h = flow.ncols()
    weighted = fmpq_mat([[cycles[i, e] * times[e] for e in range(m)] for i in range(n)])
    gram = weighted * cycles.transpose()
    currents = flow - cycles.transpose() * gram.solve(weighted * flow)
    cofactor = fmpq_mat([[cycles[i, e] * currents[e, j] for e in range(m - 1)]
                         for j in range(h) for i in range(n)])
    return (-1)**(m - 1) * cofactor.det() / (times[-1] * gram.det()**h)


def classify(graph, sources, index):
    cycles = fmpq_mat(graph.cycle_matrix())
    flow = fmpq_mat([[int(x) for x in row] for row in tree_flow(graph, sources)])
    shift = time_shift(cycles, flow)
    paths = None if shift else two_path_relation(graph, sources, cycles, flow)
    rng = random.Random(1896733 + index)
    probes = [list(range(1, graph.ne + 1)), [rng.randrange(3, 140) for _ in graph.edges]]
    values = [density(graph, cycles, flow, t) for t in probes]
    if shift or paths:
        if any(values):
            raise ArithmeticError("A claimed polynomial zero has a nonzero circuit density.")
        witness = {"resistance_shift": shift} if shift else {"two_path_relation": paths}
        result = {"index": index, "edges": list(map(list, graph.edges)), "sources": sources, **witness}
        chosen = 0
    else:
        chosen = next((k for k, value in enumerate(values) if value), None)
        if chosen is None:
            raise ArithmeticError(f"The density remains unclassified at index {index}.")
        result = {"index": index, "times": probes[chosen], "density": str(values[chosen])}
    reference = brute.density(graph, probes[chosen], sources).rational()
    value = values[chosen]
    if reference != Fraction(int(value.p), int(value.q)):
        raise ArithmeticError("The independent grounded-Laplacian density disagrees.")
    return ("zero" if shift or paths else "nonzero"), result


def build():
    result = {family: {"zero": [], "nonzero": []} for family in ("D2", "twistor")}
    for family, index, graph, sources in input_cases():
        verdict, witness = classify(graph, sources, index)
        result[family][verdict].append(witness)
    for family, expected in (("D2", (3, 67)), ("twistor", (22, 533))):
        counts = tuple(len(result[family][k]) for k in ("zero", "nonzero"))
        if counts != expected:
            raise ArithmeticError(f"Unexpected {family} classification: {counts}.")
        print(f"{family}: {counts[0]} identically zero, {counts[1]} nonzero at positive times.")
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="write the verified census")
    args = parser.parse_args()
    output = []
    for family, classifications in build().items():
        rows = [{"family": family, "density_status": status, **witness}
                for status, witnesses in classifications.items() for witness in witnesses]
        output.extend(sorted(rows, key=lambda row: row["index"]))
    target = HERE / "density_certificates.jsonl"
    if args.write:
        target.write_text("".join(json.dumps(row) + "\n" for row in output))
    elif output != [json.loads(line) for line in target.read_text().splitlines()]:
        raise ArithmeticError("The rebuilt density certificates differ from the archive.")
