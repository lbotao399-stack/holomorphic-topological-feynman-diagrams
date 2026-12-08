"""Exact fourth-order C^{4|1} kernels and every original first current.

The input is the full 63-class rooted census, generated independently of the
integration code. All arithmetic after selecting the declared sources is
rational. The integrator also accepts any rational sources and any finite
word of original currents through ``integrate_words``.
"""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import lru_cache
import importlib.util
import json
from pathlib import Path
import random
import sys
import time
from types import SimpleNamespace

import sympy
from flint import fmpq, fmpq_mpoly_ctx


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "code"))
sys.path.insert(0, str(ROOT / "explore/nonSP/verify/k4_periods"))
sys.path.insert(0, str(HERE))
from htk import Graph, SPReduction, brute
from current_minor import polynomial_det
from rational_block import BlockTriangular


def load_module(name, path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


# These are dimension-independent exact integrations on products of simplices.
_moments = load_module(
    "five_loop_simplex_moments", ROOT / "explore/circuit-general/five-loop-twistor-sp/twistor.py"
)
to_flint = _moments.to_flint
moment_plan = _moments.moment_plan
scalar_moment = _moments.scalar_moment


def inputs():
    enum = load_module("eight_dimensional_enumeration", HERE.parent / "8d-order-three/all-orders-sign/verify.py")
    records = []
    for index, graph in enumerate(enum.enumeration(4), 1):
        rng = random.Random(84000 + index)
        sources = [
            [rng.randrange(-3, 4) for _ in range(4)]
            if sum(v in edge for edge in graph["edges"]) == 2 else [0, 0, 0, 0]
            for v in range(graph["nb"])
        ]
        records.append({"index": index, "nv": graph["nb"] + 1,
                        "edges": [list(edge) for edge in graph["edges"]],
                        "aut": graph["aut"], "sources": sources})
    assert len(records) == 63
    return records


def density_terms(red, sources, ctx):
    """Signed polynomial products for the entire original current Jacobian."""
    if red.tight_plan:
        density = red.density(sources, check=2)
        yield 1, [to_flint(poly, ctx) for poly in density.factors]
        return
    graph = red.G
    outputs = [v for v in range(graph.root)
               if sum(v in edge for edge in graph.edges) == 2]
    symbols = {v: [sympy.Symbol(f"l{v}_{a}") for a in range(4)] for v in outputs}
    names = [str(x) for row in symbols.values() for x in row]
    adapter = SimpleNamespace(H=4, red=red, outputs=outputs, lam_sym=symbols,
                              lam_index={name: i for i, name in enumerate(names)})
    block = BlockTriangular(adapter, npoints=3)
    rng = random.Random(48464)
    for _ in range(2):
        point = red.random_point(rng)
        reference = brute.density(graph, red.tmap(point), sources).rational() * abs(red.jacobian_t(point))
        if reference != block.sign * block._numeric_det(red._vals(point), sources):
            raise ArithmeticError("The full original density and block determinant disagree.")
    entries = []
    for columns, component in block.rows:
        row = []
        for vector in columns:
            poly = sum((v * sources[i][component] for i, v in enumerate(vector)
                        if sources[i][component]), red.ring.zero)
            row.append(to_flint(poly, ctx))
        entries.append(row)

    @lru_cache(maxsize=None)
    def minor(step, columns):
        return polynomial_det([[entries[r][c] for c in columns]
                               for r in block.rowblocks[step]], ctx)

    for sign, choice in block.terms:
        yield sign * block.sign, [minor(step, columns) for step, columns in enumerate(choice)]


def integrate_words(graph, sources, words):
    """All words contain (original edge, holomorphic index) pairs, with repeats.

    The empty word is the bare kernel. No substitution of a current by a
    reduced edge is made. Source components must be rational numbers.
    """
    red = SPReduction(graph, D=4)
    ctx = fmpq_mpoly_ctx.get(tuple(red.coords))
    blocks = [tuple(red.coords.index(x) for x in block.indep) for block in red.blocks]
    zero = (0,) * len(red.coords)
    currents = [[to_flint(poly, ctx) for poly in row] for row in red.currents(sources)]
    inserted = []
    for word in words:
        polynomial = ctx.constant(1)
        for edge, component in word:
            polynomial *= currents[edge][component]
        inserted.append(polynomial)
    monomials = {tuple(power) for polynomial in inserted for power, value in polynomial.terms()}
    monomials.add(zero)
    moments = {power: fmpq(0) for power in monomials}
    terms = list(density_terms(red, sources, ctx))
    for sign, factors in terms:
        if all(factors):
            plan = moment_plan(factors, blocks, ctx, zero)
            for power in monomials:
                moments[power] += sign * scalar_moment(plan, power)
    values = [sum((value * moments[tuple(power)] for power, value in polynomial.terms()), fmpq(0))
              for polynomial in inserted]
    return values, red, len(terms)


def calculate(record):
    graph = Graph(record["nv"], record["edges"])
    words = [()] + [((edge, component),) for edge in range(graph.ne) for component in range(4)]
    values, red, count = integrate_words(graph, record["sources"], words)
    bare = values[0]
    currents = [values[1+4*edge:1+4*(edge+1)] for edge in range(graph.ne)]
    sources = record["sources"] + [[-sum(row[a] for row in record["sources"]) for a in range(4)]]
    for vertex, source in enumerate(sources):
        for component in range(4):
            divergence = sum((int(u == vertex) - int(v == vertex)) * currents[edge][component]
                             for edge, (u, v) in enumerate(graph.edges))
            if divergence != bare * source[component]:
                raise ArithmeticError(f"Integrated original conservation fails at vertex {vertex}.")
    return {**record, "K": str(bare), "currents": [[str(x) for x in row] for row in currents],
            "plan": "tight" if red.tight_plan else "block", "laplace_terms": count}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--workers", type=int, default=1)
    parser.add_argument("--indices", type=int, nargs="*")
    args = parser.parse_args()
    records = inputs()
    if args.indices:
        records = [record for record in records if record["index"] in args.indices]
    start = time.monotonic()
    result = []
    with ProcessPoolExecutor(max_workers=args.workers) as pool:
        futures = {pool.submit(calculate, record): record["index"] for record in records}
        for future in as_completed(futures):
            row = future.result()
            result.append(row)
            print(f"Graph {row['index']}: K={row['K']}; {row['plan']} ({row['laplace_terms']} terms)", flush=True)
    result.sort(key=lambda row: row["index"])
    path = HERE / "kernels.json"
    if args.indices:
        if args.write:
            raise ValueError("Refusing to replace the complete certificate with selected graphs.")
    elif args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif json.loads(path.read_text()) != result:
        raise ArithmeticError("The archived complete fourth-order certificate changed.")
    print(f"{len(result)} exact bare kernels; {68*len(result)} original first-current components; "
          f"{56*len(result)} integrated conservation equations; {time.monotonic()-start:.1f}s.")


if __name__ == "__main__":
    main()
