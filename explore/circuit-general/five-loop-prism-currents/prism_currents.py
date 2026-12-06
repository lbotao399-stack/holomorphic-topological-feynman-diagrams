"""Exact original-edge first currents on the 32 five-loop prism descendants."""
import argparse
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations
import gzip
import json
from math import factorial
from operator import itemgetter
from pathlib import Path
import sys

from flint import fmpq
import networkx as nx

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "five-loop-completion"
sys.path.insert(0, str(PREVIOUS))
from bulk3_periods import Bulk3Periods, encoded, polynomial_record
from certify import ROWS
from chain_currents import ChainCurrentPeriods
from current_relations import CurrentRelations
from planned_cases import candidate_trees
from htk.graph import Graph

PRISM = ((0, 1), (0, 2), (1, 2), (3, 4), (3, 5), (4, 5), (0, 3), (1, 4), (2, 5))
TABLES = HERE.parent / "assembly" / "tables"
INDICES = tuple(i for i, row in enumerate(ROWS) if row["core"] == "prism")


def file_hash(path):
    return sha256(path.read_bytes()).hexdigest()


def term_digest(rows):
    return sha256(json.dumps(rows, separators=(",", ":")).encode()).hexdigest()


@lru_cache(maxsize=None)
def push_factor(a, b, left, right, q):
    middle = a + b - q
    combined = left + right + middle
    if not (0 < a < q and 0 < b < q and middle > 0 and left > 0 and right > 0):
        raise ArithmeticError("A parallel or series fibre is outside its convergence domain.")
    num = (factorial(q-a-1)*factorial(q-b-1)*factorial(middle-1)
           * factorial(left-1)*factorial(right-1))
    den = factorial(2*q-a-b-1)*factorial(combined-1)
    return combined, fmpq(num, den)


def prism_maps(edges):
    edges = [tuple(sorted(edge)) for edge in edges]
    counts = Counter(edges)
    if len(edges) != 12 or sorted(counts.values()) != [1]*10 + [2]:
        raise ValueError("Expected a single doubled edge on the suppressed cubic graph.")
    (pair,) = (edge for edge, count in counts.items() if count == 2)
    double = [j for j, edge in enumerate(edges) if edge == pair]
    legs = []
    other_ends = []
    for vertex in pair:
        (leg,) = (j for j, edge in enumerate(edges) if j not in double and vertex in edge)
        legs.append(leg)
        other_ends.append(next(v for v in edges[leg] if v != vertex))
    special = tuple(double + legs)
    reduced = {tuple(sorted(other_ends)): 12}
    for j, edge in enumerate(edges):
        if j not in special:
            if edge in reduced:
                raise ValueError("The reduced graph is not a simple prism.")
            reduced[edge] = j
    maps = tuple(sorted(tuple(reduced[tuple(sorted((mp[u], mp[v])))] for u, v in PRISM)
                        for mp in nx.isomorphism.GraphMatcher(
                            nx.Graph(PRISM), nx.Graph(list(reduced))).isomorphisms_iter()))
    if len(maps) != 12 or any(sorted(m) != sorted(reduced.values()) for m in maps):
        raise ValueError("The contracted graph is not the triangular prism.")
    return special, maps


# On a connected proper vertex set, adding missing induced edges decreases
# the cut margin when alpha_e < q. A spanning proper edge set is compared
# with the full graph by the complementary sum of positive q-alpha_e.
def cyclic_induced_subgraphs():
    found = []
    for size in range(3, 6):
        for vertices in combinations(range(6), size):
            ids = tuple(j for j, (v, w) in enumerate(PRISM) if v in vertices and w in vertices)
            graph = nx.Graph()
            graph.add_nodes_from(vertices)
            graph.add_edges_from(PRISM[j] for j in ids)
            loops = len(ids)-size+1
            if loops > 0 and nx.is_connected(graph):
                found.append((ids, loops))
    return tuple(found)


CUTS = cyclic_induced_subgraphs()


@lru_cache(maxsize=250000)
def check_cut(powers, q):
    if (not all(0 < a < q for a in powers) or sum(powers) != 4*q
            or any(sum(powers[j] for j in ids) <= q*loops for ids, loops in CUTS)):
        raise ArithmeticError(f"Nonconvergent prism period: q={q}, powers={powers}")


class PrismPush:
    def __init__(self, edges):
        special, maps = prism_maps(edges)
        self.special = itemgetter(*special)
        self.mappers = tuple(itemgetter(*mp) for mp in maps)

    def collect(self, poly, q):
        # Accumulate before dividing by graph automorphisms; many different
        # original powers reduce to the same labelled prism power.
        labelled = {}
        first_map = self.mappers[0]
        for exponent, coefficient in poly.terms():
            powers = tuple(int(k)+1 for k in exponent)
            merged, factor = push_factor(*self.special(powers), q)
            label = first_map(powers + (merged,))
            if label not in labelled:
                check_cut(label, q)
            labelled[label] = labelled.get(label, 0) + coefficient*factor
        result = {}
        for label, coefficient in labelled.items():
            if coefficient:
                orbit = canonical(label)
                result[orbit] = result.get(orbit, 0) + coefficient
        return [[list(k), str(v)] for k, v in sorted(result.items()) if v]


PRISM_GRAPH = nx.Graph(PRISM)
AUTOMORPHISMS = tuple(itemgetter(*(PRISM.index(tuple(sorted((mp[u], mp[v])))) for u, v in PRISM))
                     for mp in nx.isomorphism.GraphMatcher(PRISM_GRAPH, PRISM_GRAPH).isomorphisms_iter())


@lru_cache(maxsize=250000)
def canonical(powers):
    return min(mp(powers) for mp in AUTOMORPHISMS)


def prepare(index):
    row = ROWS[index]
    old = json.loads((PREVIOUS / "cases" / f"bulk3_{index:03}.json").read_text())
    tree = old.get("source_cycle_tree")
    if tree is None:
        graph = Graph(row["nv"], row["edges"])
        source = [[0]*3 for _ in range(graph.nv)]
        for j, v in enumerate(row["S0"][:3]):
            source[v][j] = 1
        source[row["S0"][3]] = [-1]*3
        tree = candidate_trees(graph, source)[0][1]
    engine = Bulk3Periods(row, tree=tree)
    try:
        bare_record = polynomial_record(engine._bare)
        if "complete_bare_numerator" in old and bare_record != old["complete_bare_numerator"]:
            raise ArithmeticError("The original five-loop numerator has changed.")
        currents = ChainCurrentPeriods(engine)
        currents.prepare()
        push = PrismPush(engine._core)
        targets = [{"slot": None, "q": 8, "rows": push.collect(currents.base, 8)}]
        relations = CurrentRelations(row)
        for position in relations.free:
            edge, component = divmod(position, 3)
            targets.append({"slot": position, "q": 9,
                            "rows": push.collect(currents.numerator(edge, component), 9)})
        return {"index": index, "bare_numerator": bare_record, "tree": list(tree), "targets": targets}
    finally:
        engine.close()


def load_table(q):
    path = TABLES / f"prism_q{q}.json"
    data = json.loads(path.read_bytes())
    if int(data["q"]) != q or data["edges"] != list(map(list, PRISM)) or data["core"] != "prism":
        raise ArithmeticError("Prism period table header mismatch.")
    values = {tuple(p): tuple((key, fmpq(value)) for key, value in weights.items())
              for p, weights in data["values"]}
    if len(values) != {8: 77322, 9: 223549}[q] or len(values) != len(data["values"]):
        raise ArithmeticError("Incomplete or duplicate prism table entries.")
    return values


def contract(record, tables):
    index = record["index"]
    row = ROWS[index]
    evaluated, independent = [], {}
    bare = None
    for target in record["targets"]:
        table = tables[target["q"]]
        value = {}
        for powers, coefficient in target["rows"]:
            weight = fmpq(coefficient)
            for channel, scalar in table[tuple(powers)]:
                value[channel] = value.get(channel, 0) + weight*scalar
        exact = {key: Fraction(int(v.p), int(v.q)) for key, v in value.items() if v}
        evaluated.append({"slot": target["slot"], "q": target["q"], "orbits": len(target["rows"]),
                          "weights_sha256": term_digest(target["rows"]), "value": encoded(exact)})
        if target["slot"] is None:
            bare = exact
        else:
            independent[target["slot"]] = exact
    old = json.loads((PREVIOUS / "cases" / f"bulk3_{index:03}.json").read_text())
    if encoded(bare) != old["bare_coefficient"]:
        raise ArithmeticError(f"Independent scalar push-forward failed the bare control at {index}.")
    rel = CurrentRelations(row)
    values = rel.reconstruct(bare, independent)
    return {"index": index, "edges": row["edges"], "source_vertices": row["S0"],
            "source_cycle_tree": record["tree"], "bare_numerator": record["bare_numerator"],
            "bare": encoded(bare), "targets": evaluated, "relation_rows": len(rel.rows),
            "first_current_coefficients": [[encoded(v) for v in direction] for direction in values]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--indices", type=int, nargs="+", default=INDICES)
    parser.add_argument("--cache", type=Path, help="Optional directory for exact prepared orbit weights")
    parser.add_argument("--prepare-only", action="store_true")
    parser.add_argument("--write", action="store_true", help="Save each completed tensor in cases/")
    args = parser.parse_args()
    if set(args.indices)-set(INDICES) or (args.prepare_only and not args.cache):
        parser.error("Use prism indices and specify --cache with --prepare-only.")
    if args.cache:
        args.cache.mkdir(parents=True, exist_ok=True)
    tables = {} if args.prepare_only else {q: load_table(q) for q in (8, 9)}
    dependencies = [Path(__file__), PREVIOUS/"chain_currents.py", PREVIOUS/"planned_cases.py",
                    PREVIOUS/"current_relations.py", *[HERE.parents[2]/p for p in
                    json.loads((PREVIOUS/"cases/bulk3_014.json").read_text())["dependencies_sha256"]]]
    binding = term_digest([file_hash(p) for p in dependencies])
    for index in args.indices:
        cache = args.cache / f"{index:03}.json.gz" if args.cache else None
        if cache and cache.exists():
            with gzip.open(cache, "rt") as stream:
                record = json.load(stream)
            if record["inputs"] != binding or record["index"] != index:
                raise ArithmeticError("Stale prism numerator cache.")
        else:
            record = prepare(index)
            record["inputs"] = binding
            if cache:
                tmp = cache.with_suffix(".tmp")
                with gzip.open(tmp, "wt", compresslevel=3) as stream:
                    json.dump(record, stream, separators=(",", ":"))
                tmp.replace(cache)
        if args.prepare_only:
            print(f"Prepared graph {index}: {sum(len(t['rows']) for t in record['targets'])} orbit weights", flush=True)
            continue
        result = contract(record, tables)
        path = HERE / "cases" / f"bulk3_{index:03}.json"
        if args.write:
            path.parent.mkdir(exist_ok=True)
            path.write_text(json.dumps(result, indent=2) + "\n")
        elif result != json.loads(path.read_text()):
            raise ArithmeticError(f"Exact reintegration differs at graph {index}.")
        print(f"Integrated graph {index}: 16 currents, 48 source coefficients", flush=True)


if __name__ == "__main__":
    main()
