"""Compare modular integration with direct rational integrals of current forms."""

from fractions import Fraction
from tempfile import TemporaryDirectory
import json

from integrate import (CIRCUITS, HERE, calculation, chord_map, compile_solver,
                       elimination, gauss, modular_integral, select, orders, coefficients)
from htk.graph import Graph, polygon, theta
from htk import kernel_exact


def small_graphs(executable):
    examples = [
        ("one-loop box", polygon(4), [[1, 2, 0], [-1, 0, 3], [0, 1, 2]]),
        ("two-loop theta", theta(1, 3, 3)[0],
         [[1, 0, 0], [0, 1, 0], [0, 0, 1], [2, -1, 0], [1, 2, 3]]),
    ]
    checks = []
    for name, graph, sources in examples:
        result = calculation(-1, graph, sources, executable, True, 1, [4])
        bare = kernel_exact(graph, sources)
        if not bare or Fraction(result["bare"]) != bare:
            raise ArithmeticError(f"The independent bare integral failed on {name}.")
        for e in range(graph.ne):
            for j in range(3):
                expected = kernel_exact(graph, sources, powers={(e, j): 1})
                if Fraction(result["original_first_currents"][e][j]) != expected:
                    raise ArithmeticError(f"The independent current integral failed on {name}.")
        checks.append({"graph": name, "bare": str(bare), "original_components": graph.ne*3})

    # The three-loop tetrahedron value is independently known. Expand its complete
    # nine-variable Jacobian and integrate its monomials with rational Dirichlet moments.
    edges = [(0,4),(0,7),(1,2),(1,4),(1,5),(2,3),(2,6),(3,4),(5,6),(5,7)]
    graph = Graph(8, edges)
    sources = [[0, 0, 0] for _ in range(7)]
    sources[0], sources[3], sources[6] = [1,0,0], [0,1,0], [0,0,1]
    result = calculation(-1, graph, sources, executable, True, 1, [2])
    red, _ = chord_map(graph, sources, elimination(graph, sources, 2))
    density = red.poly_density(sources)
    bare = red.integrate(density)
    if bare != Fraction(-1, 77760) or Fraction(result["bare"]) != bare:
        raise ArithmeticError("The direct tetrahedron value differs.")
    for e, current in enumerate(red.y_poly):
        for j, poly in enumerate(current):
            if red.integrate(density, poly) != Fraction(result["original_first_currents"][e][j]):
                raise ArithmeticError("The direct tetrahedron moment differs.")
    checks.append({"graph": "three-loop K4 subdivision", "bare": str(bare), "original_components": 30})
    return checks


def distinct_chart(executable):
    from integrate import input_cases
    graph, sources = next((g,s) for family,i,g,s in input_cases() if family == "twistor" and i == 59)
    stored = json.loads((HERE/"bare_059.json").read_text())
    # A second vertex order gives a different coordinate polynomial on the cube.
    _, plan, _, chord, bounds = select(graph, sources, False, [0])
    if list(map(list, plan)) == stored["plan"]:
        raise ArithmeticError("The control must use a distinct elimination order.")
    calculated = calculation(59, graph, sources, executable, False, 2, [0])
    if calculated["bare"] != stored["bare"]:
        raise ArithmeticError("Two complete five-loop charts give different integrals.")
    return {"graph": 59, "plan": calculated["plan"], "bare": calculated["bare"],
            "nodes_per_prime": calculated["nodes_per_prime"],
            "primes": len(calculated["raw_cubature_residues"])}


if __name__ == "__main__":
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    with TemporaryDirectory(prefix="twistor-controls-") as folder:
        binary = compile_solver(folder)
        results = {"direct_rational_integrals": small_graphs(binary),
                   "second_five_loop_chart": distinct_chart(binary)}
    dest = HERE/"controls.json"
    if args.write:
        dest.write_text(json.dumps(results, indent=2)+"\n")
    elif results != json.loads(dest.read_text()):
        raise ArithmeticError("An independent control changed.")
    print(json.dumps(results))
