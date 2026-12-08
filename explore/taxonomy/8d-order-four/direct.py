"""Independent expanded Jacobian integration in the original cotree currents.

This does not use local chain determinants, block rows, their Laplace expansion,
or the cached factorized simplex integration used for the census.
"""

from functools import lru_cache
from math import factorial, prod
import argparse
import json
import time

from flint import fmpq, fmpq_mpoly_ctx

from integrate import HERE, Graph, SPReduction, inputs, to_flint, polynomial_det


def calculate(record, *, all_currents=True, extra_words=()):
    graph = Graph(record["nv"], record["edges"])
    red = SPReduction(graph, D=4)
    ctx = fmpq_mpoly_ctx.get(tuple(red.coords))
    currents = red.currents(record["sources"])
    matrix = [[to_flint(currents[edge][a].diff(x), ctx)
               for x in red.ring.gens] for edge in graph.cotree() for a in range(4)]
    density = red.orientation * polynomial_det(matrix, ctx)
    print(f"Graph {record['index']}: direct determinant has {len(density)} terms", flush=True)
    blocks = [tuple(red.coords.index(x) for x in block.indep) for block in red.blocks]

    @lru_cache(maxsize=None)
    def simplex_integral(power):
        return fmpq(prod(factorial(p) for p in power), factorial(sum(power) + len(power)))

    # One fully expanded original Jacobian is integrated. Each prefix stores
    # an ordinary exact marginal polynomial. All required first-current powers
    # are kept, including powers that disappear from the bare marginal.
    zero = (0,) * len(red.coords)
    powers = {zero}
    extra = []
    for word in extra_words:
        polynomial = ctx.constant(1)
        for edge, component in word:
            polynomial *= to_flint(currents[edge][component], ctx)
        extra.append(polynomial)
        powers.update(tuple(power) for power, coefficient in polynomial.terms())
    if all_currents:
        powers.update(tuple(power) for row in currents for polynomial in row for power in polynomial)
    powers = sorted(powers)
    states = {(): density}
    eliminated = []
    for block in sorted(blocks, key=lambda b: (-len(b), b)):
        next_eliminated = eliminated + list(block)
        requests = {tuple(power[i] for i in next_eliminated): power for power in powers}
        next_states = {}
        for prefix, power in requests.items():
            previous = states[tuple(power[i] for i in eliminated)]
            marginal = {}
            for exponent, coefficient in previous.terms():
                integrated = tuple(int(exponent[i]) + power[i] for i in block)
                free = list(exponent)
                for i in block:
                    free[i] = 0
                free = tuple(free)
                marginal[free] = marginal.get(free, 0) + coefficient * simplex_integral(integrated)
            next_states[prefix] = ctx.from_dict(marginal)
        states = next_states
        eliminated = next_eliminated
    moments = {power: (states[tuple(power[i] for i in eliminated)].leading_coefficient()
                       if states[tuple(power[i] for i in eliminated)] else fmpq(0))
               for power in powers}
    bare = moments[zero]
    result = {"index": record["index"], "density_terms": len(density), "K": str(bare)}
    if all_currents:
        result["currents"] = [[str(sum((fmpq(int(c.numerator), int(c.denominator)) *
                                       moments[tuple(power)]
                                       for power,c in polynomial.items()), fmpq(0)))
                               for polynomial in row] for row in currents]
    if extra_words:
        result["extra_words"] = [[list(pair) for pair in word] for word in extra_words]
        result["extra_values"] = [str(sum((coefficient * moments[tuple(power)]
                                          for power,coefficient in polynomial.terms()), fmpq(0)))
                                  for polynomial in extra]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("indices", type=int, nargs="*", default=[1,13,63])
    parser.add_argument("--bare", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    start = time.monotonic()
    records = inputs()
    result = [calculate(records[index-1], all_currents=not args.bare) for index in args.indices]
    archive = HERE / "kernels.json"
    if archive.exists():
        census = {row["index"]: row for row in json.loads(archive.read_text())}
        for row in result:
            for key in ("K", "currents"):
                if key in row:
                    assert row[key] == census[row["index"]][key], (row["index"], key)
    if args.write:
        (HERE / "direct.json").write_text(json.dumps(result, indent=2) + "\n")
    else:
        path = HERE / "direct.json"
        stored = {row["index"]: row for row in json.loads(path.read_text())} if path.exists() else {}
        for row in result:
            if row["index"] in stored:
                for key,value in row.items():
                    assert stored[row["index"]][key] == value
            else:
                print(json.dumps(row, indent=2))
    print(f"{len(result)} separate exact Jacobian integrations; {time.monotonic()-start:.1f}s.")


if __name__ == "__main__":
    main()
