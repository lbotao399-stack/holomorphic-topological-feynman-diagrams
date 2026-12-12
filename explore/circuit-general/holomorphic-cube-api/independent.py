"""Complete small atlases under independent original-edge mutations.

This checks every chart, rather than selecting chart samples.  The original
grounded Kirchhoff solve and every omitted-edge cofactor supply the targets.
The separate all-dimension proof is recorded in independent-review.md.
"""

from fractions import Fraction
from pathlib import Path
from math import prod
import argparse
import hashlib
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "code"))
from htk import brute
from htk.graph import Graph, polygon
from htk.holomorphic_cubes import HolomorphicCubes


def calculate():
    originals = [
        (1, Graph(2, [(0, 1)] * 3)),
        (2, Graph(4, [(0, 2), (2, 1), (0, 3), (3, 1), (0, 1)])),
        (3, Graph(6, [(0, 2), (2, 3), (3, 1), (0, 4), (4, 5),
                     (5, 1), (0, 1)])),
        (3, polygon(4)),
        (4, polygon(5)),
    ]
    charts = current_entries = cofactors = mutations = 0
    records = []
    for H, original in originals:
        for mutation in range(4):
            order = list(range(original.ne))
            if mutation & 1:
                order = order[1:] + order[:1]
            if mutation & 2:
                order = list(reversed(order))
            graph = original.reverse_edges(
                [e for e in range(original.ne) if (e + mutation) % 3 == 0]
            ).permute_edges(order)
            sources = [[Fraction((v + 2) ** (a + 1) - 2 * a - 1, v + a + 3)
                        for a in range(H)] for v in range(graph.nv - 1)]
            atlas = HolomorphicCubes(graph, sources, H=H, check=0)
            values = []
            for cube in atlas.charts():
                point = tuple(Fraction(2 * j + 3, 5 * j + 8)
                              for j in range(cube.dimension))
                times = cube.time_map(point)
                currents = brute.currents(graph, times, sources)
                assert cube.currents(point) == tuple(map(tuple, currents))
                expected = brute.density(graph, times, sources,
                                         check_basic=True).rational()
                expected *= prod(times) / prod(point)
                assert cube.density(point) == expected
                located, inverse = atlas.locate(times)
                assert located.position == cube.position and inverse == point
                assert all(all(value >= 0 for value in exponent)
                           for exponent in cube.weight_exponents)
                assert sum(not any(exponent)
                           for exponent in cube.weight_exponents) == 1
                old_sign = cube.orientation * (-1) ** (
                    graph.loops * (graph.loops - 1) // 2)
                if H % 2 and expected and cube.sign != old_sign:
                    altered = cube.density(point) * cube.sign * old_sign
                    assert altered != expected
                    mutations += 1
                current_entries += graph.ne * H
                cofactors += graph.ne
                charts += 1
                values.append([cube.position, str(expected)])
            records.append({"H": H, "edges": graph.edges,
                            "sources": [[str(x) for x in row] for row in sources],
                            "spanning_trees": atlas.tree_count,
                            "complete_charts": atlas.chart_count,
                            "original_density_values": values})
    files = [Path(__file__), ROOT / "code/htk/holomorphic_cubes.py",
             ROOT / "code/htk/forest_cubes.py", ROOT / "code/htk/graph.py",
             ROOT / "code/htk/brute.py", ROOT / "code/htk/treeflow.py"]
    return {
        "complete_graph_atlases": len(records),
        "all_charts_checked": charts,
        "all_original_current_entries": current_entries,
        "all_original_density_cofactors": cofactors,
        "odd_H_old_sign_failures": mutations,
        "graphs": records,
        "input_sha256": {str(path.relative_to(ROOT)):
                         hashlib.sha256(path.read_bytes()).hexdigest()
                         for path in files},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    actual = calculate()
    path = HERE / "independent.json"
    if args.write:
        path.write_text(json.dumps(actual, sort_keys=True, indent=2) + "\n")
    else:
        assert json.loads(path.read_text()) == json.loads(json.dumps(actual))
    print(json.dumps({key: value for key, value in actual.items()
                      if key not in ("graphs", "input_sha256")}, sort_keys=True))
