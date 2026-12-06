"""Exact integration of the five-loop twistor series-parallel census."""

import argparse
from concurrent.futures import ProcessPoolExecutor
import sys
from pathlib import Path
from functools import lru_cache
from math import factorial, prod
from types import SimpleNamespace
import json
import random

import sympy
from flint import fmpq, fmpq_mpoly_ctx

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(ROOT / "explore/physics/6d-nilpotency"))
sys.path.insert(0, str(ROOT / "explore/six-d-Q3"))
sys.path.insert(0, str(ROOT / "explore/nonSP/verify/k4_periods"))
from htk import Graph, SPReduction
from htk import brute
from current_minor import polynomial_det
import kern
from blocktri import BlockTriangular

HISTORICAL = HERE.parent / "fiveloop"
ROWS = [json.loads(line) for line in (HISTORICAL / "d3_sp_twistor.jsonl").read_text().splitlines()]


def to_flint(poly, ctx):
    return ctx.from_dict({tuple(exp): fmpq(int(c.numerator), int(c.denominator)) for exp, c in poly.items()})


@lru_cache(maxsize=None)
def moment(powers):
    return fmpq(prod(factorial(k) for k in powers), factorial(sum(powers) + len(powers)))


class SimplexMoment:
    """One simplex integration, with original polynomial factors or previous integrals as inputs."""

    def __init__(self, factors, block, ctx):
        self.factors = factors
        self.block = block
        self.ctx = ctx
        self.eliminated = sorted(
            set(block).union(*(p.eliminated for p in factors if isinstance(p, SimplexMoment)))
        )
        self.cache = {}

    def value(self, powers):
        key = tuple(powers[i] for i in self.eliminated)
        if key not in self.cache:
            factors = [p.value(powers) if isinstance(p, SimplexMoment) else p for p in self.factors]
            product = self.ctx.constant(1)
            for factor in sorted(factors, key=len):
                product *= factor
            coefficients = {}
            for exponent, value in product.terms():
                shifted = tuple(int(exponent[i]) + powers[i] for i in self.block)
                free = list(exponent)
                for i in self.block:
                    free[i] = 0
                monomial = tuple(free)
                coefficients[monomial] = coefficients.get(monomial, 0) + value * moment(shifted)
            self.cache[key] = self.ctx.from_dict(coefficients)
        return self.cache[key]


def moment_plan(factors, blocks, ctx, zero):
    # The possible free-variable set uses the polynomial supports before
    # integration. A cancellation in the bare moment can disappear after insertion.
    active = [
        (poly, {i for i, degree in enumerate(poly.degrees()) if degree > 0}, len(poly)) for poly in factors
    ]
    remaining = list(blocks)
    while remaining:

        def cost(block):
            return prod(max(1, size) for _, indices, size in active if indices.intersection(block)), -len(
                block
            )

        block = min(remaining, key=cost)
        remaining.remove(block)
        selected = [(p, ids) for p, ids, _ in active if ids.intersection(block)]
        active = [(p, ids, size) for p, ids, size in active if not ids.intersection(block)]
        free = set().union(*(ids for _, ids in selected)).difference(block)
        step = SimplexMoment([p for p, _ in selected], block, ctx)
        active.append((step, free, len(step.value(zero))))
    if any(indices for _, indices, _ in active):
        raise ArithmeticError("Unintegrated simplex variable.")
    return [p for p, _, _ in active]


def scalar_moment(plan, exponent):
    factors = (p.value(exponent) if isinstance(p, SimplexMoment) else p for p in plan)
    return prod(poly.leading_coefficient() if poly else 0 for poly in factors)


def density_terms(red, lam, ctx):
    """Yield signed products of polynomial factors of the full ratio Jacobian."""
    if red.tight_plan:
        density = red.density(lam, check=2)
        yield 1, [to_flint(p, ctx) for p in density.factors]
        return

    graph = red.G
    outputs = [i for i in range(graph.nv - 1) if sum(i in edge for edge in graph.edges) == 2]
    if any(any(row) for i, row in enumerate(lam) if i not in outputs):
        raise ValueError("Unexpected nonzero source at a trivalent vertex.")
    symbols = {i: [sympy.Symbol(f"l{i}_{j}") for j in range(3)] for i in outputs}
    names = [str(x) for row in symbols.values() for x in row]
    adapter = SimpleNamespace(
        red=red, outputs=outputs, lam_sym=symbols, lam_index={s: i for i, s in enumerate(names)}
    )
    # The inherited auxiliary modular representation packs 15 ratio coordinates.
    # Only the original rational transfer rows and the orientation are used below.
    old_bits, old_mask = kern.BITS, kern.MASK
    try:
        kern.BITS, kern.MASK = 4, 15
        bt = BlockTriangular(adapter, npoints=3)
    finally:
        kern.BITS, kern.MASK = old_bits, old_mask
    rng = random.Random(1869)
    for _ in range(2):
        point = red.random_point(rng)
        direct = brute.density(graph, red.tmap(point), lam).rational() * abs(red.jacobian_t(point))
        if direct != bt.sign * bt._numeric_det(red._vals(point), lam):
            raise ArithmeticError("The signed block Jacobian differs from the original density.")
    entries = []
    for columns, component in bt.rows:
        row = []
        for vector in columns:
            poly = sum(
                (v * lam[i][component] for i, v in enumerate(vector) if lam[i][component]), red.ring.zero
            )
            row.append(to_flint(poly, ctx))
        entries.append(row)

    @lru_cache(maxsize=None)
    def minor(block, columns):
        return polynomial_det([[entries[r][c] for c in columns] for r in bt.rowblocks[block]], ctx)

    for sign, choice in bt.terms:
        factors = [minor(block, columns) for block, columns in enumerate(choice)]
        yield sign * bt.sign, factors


def calculate(record):
    graph = Graph(record["nv"], record["edges"])
    red = SPReduction(graph, D=3)
    ctx = fmpq_mpoly_ctx.get(tuple(red.coords))
    blocks = [tuple(red.coords.index(x) for x in block.indep) for block in red.blocks]
    zero = (0,) * len(red.coords)
    terms = list(density_terms(red, record["sources"], ctx))
    current_polys = red.currents(record["sources"])
    monomials = {tuple(k) for row in current_polys for poly in row for k in poly}
    monomials.add(zero)
    moments_by_power = {k: fmpq(0) for k in monomials}
    for sign, factors in terms:
        if all(factors):
            plan = moment_plan(factors, blocks, ctx, zero)
            for k in monomials:
                moments_by_power[k] += sign * scalar_moment(plan, k)
    value = moments_by_power[zero]
    moments = [
        [
            sum(
                moments_by_power[tuple(k)] * fmpq(int(c.numerator), int(c.denominator))
                for k, c in poly.items()
            )
            for poly in row
        ]
        for row in current_polys
    ]
    sources = record["sources"] + [[-sum(row[j] for row in record["sources"]) for j in range(3)]]
    for vertex, source in enumerate(sources):
        for component in range(3):
            div = sum(
                (int(u == vertex) - int(v == vertex)) * moments[e][component]
                for e, (u, v) in enumerate(graph.edges)
            )
            if div != value * source[component]:
                raise ArithmeticError(f"Integrated conservation failed at vertex {vertex}.")
    return {
        "index": record["idx"],
        "set": record["set"],
        "K": str(value),
        "currents": [[str(x) for x in current] for current in moments],
        "plan": "tight" if red.tight_plan else "block",
        "laplace_terms": len(terms),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="Refresh the complete 85-value census.")
    parser.add_argument("--workers", type=int, default=1, help="Number of independent graph integrations.")
    args = parser.parse_args()
    if args.workers < 1:
        parser.error("--workers must be positive.")
    from htk.graph import from_networkx
    import networkx as nx

    enum = json.loads((HISTORICAL / "enum_d3.json").read_text())["twistor"]
    indexed = [(kind, row) for kind in ("tree", "unicyclic") for row in enum[kind]]
    expected = {i for i, (_, row) in enumerate(indexed) if row["cls"] == "SP"}
    if len(ROWS) != 85 or {r["idx"] for r in ROWS} != expected:
        raise ArithmeticError("The stored inputs do not exhaust the series-parallel census.")
    results = []
    known = 0
    for record in ROWS:
        index = record["idx"]
        kind, row = indexed[index]
        graph, labels = from_networkx(nx.Graph([tuple(e) for e in row["edges"]]), root=row["O"])
        rng = random.Random(1000 * index + 7)
        sources = {labels[v]: [rng.randint(-3, 3) for _ in range(3)] for v in row["S0"] if v != row["O"]}
        full = [sources.get(v, [0, 0, 0]) for v in range(graph.nv - 1)]
        if (
            record["set"] != kind
            or record["nv"] != graph.nv
            or record["edges"] != list(map(list, graph.edges))
            or record["sources"] != full
        ):
            raise ArithmeticError(f"Historical orientation or source mismatch on graph {index}.")
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        computed = list(pool.map(calculate, ROWS))
    for record, answer in zip(ROWS, computed):
        index = record["idx"]
        if not record["K"].startswith("FAILED"):
            if answer["K"] != record["K"]:
                raise ArithmeticError(f"Historical exact result differs on graph {index}.")
            known += 1
        else:
            print(f"Graph {index}: {answer['K']}", flush=True)
        results.append(answer)
    path = HERE / "kernels.json"
    if args.write:
        path.write_text(json.dumps(results, indent=2) + "\n")
    elif json.loads(path.read_text()) != results:
        raise ArithmeticError("The complete five-loop twistor census changed.")
    print(
        f"{len(results)} complete rational kernels; {known} previous values agree; "
        f"{len(results) - known} previous timeouts resolved; 4,080 integrated current components."
    )


if __name__ == "__main__":
    main()
