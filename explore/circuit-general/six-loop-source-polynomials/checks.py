"""Check the all-source formula against original currents and complete period integrals."""
import argparse
from fractions import Fraction
from itertools import product
import json
from math import prod

from weights import FIBRES, FIXTURES, HERE, SeriesReduction, graph_for
from source_polynomial import evaluate
from core_sample import CoreSampler
from htk import brute

def original_node(graph, sources, reduction, g):
    """Open five-node rational interpolation on each of the three intervals."""
    resistance = [Fraction(1, int(c)) for c in g]
    intervals = [i for i, chain in enumerate(reduction.chains) if chain.length == 2]
    if len(intervals) != 3:
        raise ArithmeticError("Expected three subdivided core edges.")
    weights = [Fraction(k, 20) for k in (11, -14, 26, -14, 11)]
    for degree in range(6):
        if sum(w*Fraction(j, 6)**degree for j, w in enumerate(weights, 1)) != Fraction(1, degree+1):
            raise ArithmeticError("The rational interval rule lost a moment.")
    value = 0
    for nodes in product(range(1, 6), repeat=3):
        fractions = [(Fraction(1),)] * len(g)
        for chain, j in zip(intervals, nodes):
            x = Fraction(j, 6)
            fractions[chain] = (x, 1-x)
        times = reduction.times(resistance, fractions)
        polynomial = brute.symanzik_U(graph, times)**8 * brute.density(graph, times, sources).rational()
        value += prod(weights[j-1] for j in nodes) * polynomial
    return value * prod(int(x)**5 for x in g)


def enclosure(value):
    # Positive Euler differences for alternating zeta, each bounded by one.
    from math import comb
    low = high = Fraction(value["1"])
    for k in (3, 5):
        partial = sum(sum(Fraction((-1)**j*comb(n,j), (j+1)**k) for j in range(n+1)) / 2**(n+1)
                      for n in range(64))
        factor = Fraction(value[f"z{k}"]) / (1-Fraction(1, 2**(k-1)))
        endpoints = [factor*partial, factor*(partial+Fraction(1, 2**64))]
        low, high = low+min(endpoints), high+max(endpoints)
    assert low <= high
    return [low*10**22//1, -((-high*10**22)//1)]


def checks(threads):
    output = {}
    for shape, allocation, filename in FIXTURES:
        graph = graph_for(allocation)
        baseline = json.loads((FIBRES / filename).read_text())
        generic = baseline["full_balanced_sources"]
        if baseline["original_oriented_edges"] != list(map(list, graph.edges)):
            raise ArithmeticError("The comparison uses a different orientation.")
        reduced = SeriesReduction(graph, generic)
        # The raw 12-by-12 determinant includes the three columns eliminated
        # by the independent compiled 9-by-9 sampler.
        import numpy as np
        g = np.array([1 + j % 6 for j in range(10)], dtype=np.int64)
        direct = original_node(graph, generic, reduced, g)
        prime = 2147483647
        compressed = int(CoreSampler(reduced, threads=threads).samples(g[None, :], prime)[0])
        if direct.numerator * pow(direct.denominator, -1, prime) % prime != compressed:
            raise ArithmeticError("The complete original rational node disagrees with the compiled sampler.")
        known = evaluate(shape, generic, threads, verbose=True)
        if known["channels"] != baseline["exact_value"]:
            raise ArithmeticError("The source polynomial differs from the independent fixed-source integration.")
        three = [[0, 0] for _ in range(5)] + [[1, 0], [0, 1], [-1, -1]]
        restricted = evaluate(shape, three, threads, verbose=True)
        interval = enclosure(restricted["channels"])
        if (shape == "triangle" and interval != [0, 0]) or (shape != "triangle" and interval[0] <= 0 <= interval[1]):
            raise ArithmeticError("The bivalent-source zero/nonzero test failed.")
        print(shape, "three bivalent sources", restricted["channels"], "bounds over 10^22", interval, flush=True)
        output[shape] = {"original_node_conductances": g.tolist(), "original_rational_node": str(direct),
                         "original_node_mod_prime": compressed, "prime_for_node_check": prime,
                         "reference_sources": generic, "reference": known,
                         "bivalent_sources": three, "bivalent": restricted, "bivalent_interval_over_10_to_22": interval}
    return output


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    result = checks(args.threads)
    path = HERE / "checks.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_text()):
        raise ArithmeticError("The exact source-polynomial controls differ.")
    print("All three old source frames, three bivalent-source polynomials and 375 original determinants verified.")
