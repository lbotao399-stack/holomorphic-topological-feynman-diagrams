"""Independent grounded-current replay of complete all-H cube integrals."""

from fractions import Fraction
from math import prod
from pathlib import Path
import argparse
import json
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "code"))
from htk import brute
from htk.bulk_kernels import evaluate_bulk
from htk.forest_cubes import ForestCubes
from htk.graph import Graph, polygon
from htk.holomorphic_cubes import HolomorphicCubes, ExactHolomorphicCubeSeries, HolomorphicCubeBudgetExceeded
from htk.spred import sp_reduce


def paths(H, loops):
    edges, vertex = [], 2
    for length in [H]*loops+[1]:
        last = 0
        for unused in range(length-1):
            edges.append((last, vertex))
            last, vertex = vertex, vertex+1
        edges.append((last, 1))
    return Graph(vertex, edges)


def raise_dimension(graph):
    edges, vertex = [], graph.nv
    cotree = set(graph.cotree())
    for e, (a, b) in enumerate(graph.edges):
        if e in cotree:
            edges.extend(((a, vertex), (vertex, b)))
            vertex += 1
        else:
            edges.append((a, b))
    return Graph(vertex, edges)


def original_derivatives(cube, point):
    graph, H = cube.atlas.G, cube.atlas.H
    times = cube.time_map(point)
    currents = brute.currents(graph, times, cube.atlas.sources)
    incidence = graph.incidence()
    result = [[[Fraction(0)]*cube.dimension for unused in range(H)] for unused in graph.edges]
    for j in range(cube.dimension):
        logarithmic = [Fraction(exponent[j], point[j]) for exponent in cube.time_exponents]
        incoming = [[sum(incidence[e][v]*logarithmic[e]*currents[e][a] for e in range(graph.ne))
                     for a in range(H)] for v in range(graph.nv-1)]
        response = brute.currents(graph, times, incoming)
        for e in range(graph.ne):
            for a in range(H):
                result[e][a][j] = response[e][a]-logarithmic[e]*currents[e][a]
    return tuple(tuple(tuple(row) for row in edge) for edge in result)


def compute():
    specifications = [(H, n, paths(H, n))
                      for H, n in [(1,1),(2,1),(3,1),(4,1),(5,1),
                                   (1,2),(2,2),(3,2),(4,2),
                                   (1,3),(2,3),(3,3),(1,4),(2,4),(1,5),(2,5)]]
    tetrahedron = Graph(5, [(0,4),(4,1),(0,2),(0,3),(1,2),(1,3),(2,3)])
    bipartite = Graph(6, [(a,b) for a in range(3) for b in range(3,6)])
    specifications += [(2,3,tetrahedron),(3,3,raise_dimension(tetrahedron)),
                       (2,4,bipartite),(3,4,raise_dimension(bipartite))]
    specifications += [(H, 2, paths(H,2).reverse_edges((0,2)).permute_edges(
        list(reversed(range(2*H+1))))) for H in (1,3)]
    graphs, points, derivatives, cofactors, odd_sign_controls = [], 0, 0, 0, 0
    for H, loops, graph in specifications:
        sources = [[Fraction((v+1)**(a+1)+a+1, v+a+2) for a in range(H)] for v in range(graph.nv-1)]
        atlas = HolomorphicCubes(graph, sources, H=H, check=0)
        positions = sorted({0, atlas.chart_count//2, atlas.chart_count-1})
        values = []
        for position in positions:
            cube = atlas.chart(position)
            point = tuple(Fraction(j+2, 2*j+5) for j in range(cube.dimension))
            times = cube.time_map(point)
            original = brute.currents(graph, times, sources)
            assert cube.currents(point) == tuple(map(tuple, original))
            assert cube.current_jacobian(point) == original_derivatives(cube, point)
            derivatives += graph.ne*H*cube.dimension
            expected = brute.density(graph, times, sources, check_basic=True).rational()
            expected *= prod(times)/prod(point)
            assert cube.density(point) == expected
            cofactors += graph.ne
            found, restored = atlas.locate(times)
            assert (found.position, restored) == (position, point)
            word = ((0,H-1),(graph.ne-1,0),(0,H-1))
            assert cube.density(point, word) == expected*prod(original[e][a] for e,a in word)
            for corner in ((Fraction(0),)*cube.dimension, (Fraction(1),)*cube.dimension):
                assert len(cube.currents(corner)) == graph.ne
                assert len(cube.current_jacobian(corner)) == graph.ne
            bounds = tuple((x-Fraction(1,100), x+Fraction(1,100)) for x in point)
            midpoint, interval = cube._cell(bounds,word)
            assert interval.lower <= cube.density(point,word) <= interval.upper
            for shifted in (tuple(a for a,b in bounds),tuple(b for a,b in bounds)):
                assert interval.lower <= cube.density(shifted,word) <= interval.upper
            if H%2 and expected and cube.sign != cube.orientation*(-1)**(loops*(loops-1)//2):
                odd_sign_controls += 1
            values.append([position,str(expected),str(interval.lower),str(interval.upper)])
            points += 1
        graphs.append({"H":H,"loops":loops,"vertices":graph.nv,"edges":graph.edges,
                       "trees":atlas.tree_count,"charts":atlas.chart_count,"controls":values})
        print(f"H={H}, loops={loops}: complete original-current and orientation controls passed",flush=True)
    assert odd_sign_controls
    # An exact independent simplex/SP value controls every cell of small atlases.
    integrals = []
    for H in (1,2,3):
        graph = polygon(H+1)
        sources = [[int(v==a) for a in range(H)] for v in range(H)]
        word = ((0,H-1),(0,H-1))
        expected = sp_reduce(graph,D=H).integrate(sources,T=0,powers={(0,H-1):2},check=2)
        integral = HolomorphicCubes(graph,sources,H=H).series(word)
        rows = list(integral.terms(1))
        for row in rows:
            assert row.lower <= expected <= row.upper
            assert abs(row.partial_sum-expected) <= row.error_bound
        assert sum(row.term for row in rows) == rows[-1].partial_sum
        integrals.append({"H":H,"word":word,"expected":str(expected),
                          "levels":[[row.order,str(row.lower),str(row.upper),str(row.partial_sum)] for row in rows]})
    small = evaluate_bulk(polygon(2),[[1]],H=1,T=0,route="circuit")
    assert isinstance(small,ExactHolomorphicCubeSeries)
    enclosed = small.enclose(Fraction(1,100),max_cells=10000)
    expected = sp_reduce(polygon(2),D=1).integrate([[1]],T=0,check=2)
    assert enclosed.lower <= expected <= enclosed.upper
    assert enclosed.upper-enclosed.lower <= Fraction(1,100)
    try:
        small.interval(1,max_cells=3)
    except HolomorphicCubeBudgetExceeded:
        pass
    else:
        raise AssertionError("an incomplete chart level was accepted")
    graph = tetrahedron
    sources = [[1,2],[3,5],[7,11],[13,17]]
    fallback = evaluate_bulk(graph,sources,H=2,T=0,
                             polynomial_options={"max_terms":1,"max_total_terms":1,"max_minors":1})
    assert isinstance(fallback,ExactHolomorphicCubeSeries)
    assert fallback.original_sources == tuple(map(tuple,sources))
    high = evaluate_bulk(polygon(2),[[1]],H=1,T=0,word=((0,0),)*100,route="circuit")
    assert len(high.original_word)==100
    return {"graphs":graphs,"original_points":points,"full_current_derivative_entries":derivatives,
            "all_original_cofactors":cofactors,"odd_dimension_sign_mutations_detected":odd_sign_controls,
            "complete_integrals":integrals,
            "requested_width":"1/100","enclosure":[str(enclosed.lower),str(enclosed.upper)],
            "enclosure_cells":enclosed.evaluations,"polynomial_budget_fallback":True,
            "full_repeated_word_length":100,"incomplete_level_rejected":True}


if __name__ == "__main__":
    parser=argparse.ArgumentParser(); parser.add_argument("--write",action="store_true")
    args=parser.parse_args(); actual=compute(); path=Path(__file__).with_name("checks.json")
    if args.write:
        path.write_text(json.dumps(actual,indent=2)+"\n")
    else:
        assert json.loads(path.read_text()) == json.loads(json.dumps(actual)), "the exact receipt changed"
    print("All complete holomorphic cube controls agree exactly.")
