"""Independent grounded-Gaussian checks of the complete Fourier boundary API."""

import argparse
from fractions import Fraction as F
from itertools import combinations
import json
from math import comb, factorial, prod
from pathlib import Path
import random
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "code"))

from htk import brute
from htk.bulk_fourier_boundary import ExactFourierBoundary, FourierBoundaryBudgetExceeded
from htk.bulk_kernels import evaluate_bulk
from htk.bulk_momentum import FourierBulkKernel, _exp_minus, _sqrt_bounds
from htk.forest_cubes import _Interval
from htk.graph import Graph, polygon, theta
from htk.linalg import basic_coefficient, det, wedge_all
from htk.topological_polynomial import _q, rational


def grounded_data(graph, sources, momenta, times, H, T, word=(), contacts=True):
    """Vertex inverse, a different cycle tree, and complete exterior forms.

    This routine does not import the new circuit interval or cofactor helpers.
    Off-diagonal covariances come from the grounded vertex response.
    """
    order = list(reversed(range(graph.ne)))
    tree = [order[e] for e in graph.permute_edges(order).spanning_tree()]
    cycles = graph.cycle_matrix(tree)
    response = brute.response(graph, times)
    incidence = graph.incidence()
    covariance = [[sum(response[e][v]*incidence[f][v] for v in range(graph.nv-1))/(2*times[f])
                   for f in range(graph.ne)] for e in range(graph.ne)]
    real = brute.currents(graph, times, momenta)
    hol = brute.currents(graph, times, sources)

    def wick(slots, component):
        if not slots:
            return F(1)
        e, rest = slots[0], slots[1:]
        value = real[e][component]*wick(rest, component)
        if contacts:
            for j, f in enumerate(rest):
                value -= covariance[e][f]*wick(rest[:j]+rest[j+1:], component)
        return value

    forms = []
    for component in range(T):
        form = {}
        for slots in combinations(range(graph.ne), graph.loops):
            coefficient = det([[row[e] for e in slots] for row in cycles])*wick(slots, component)
            if coefficient:
                form[sum(1 << e for e in slots)] = coefficient
        forms.append(form)
    forms.extend(brute.psi_forms(graph, times, hol, cycles))
    coefficient = basic_coefficient(wedge_all(forms), times)
    coefficient *= prod(hol[e][a] for e, a in word)
    determinant = brute.symanzik_U(graph, times, cycles)
    energy = sum(times[e]*real[e][a]**2 for e in range(graph.ne) for a in range(T))
    return (coefficient/determinant**(H+T//2), determinant if T % 2 else F(1), energy)


def inputs():
    k33 = [(a,b) for a in range(3) for b in range(3,6)]
    tetrahedron = Graph(5, [(0,4),(1,4),(0,2),(0,3),(1,2),(1,3),(2,3)])
    four_paths = Graph(8, [(0,1),(1,2),(2,7),(0,3),(3,4),(4,7),(0,5),(5,7),(0,6),(6,7)])
    return [
        (polygon(2),0,1), (polygon(3),1,1), (polygon(4),1,2), (polygon(4),0,3),
        (theta(2,2,1)[0],1,1), (theta(2,2,1)[0],0,2),
        (theta(3,2,2)[0],2,1), (theta(3,2,2)[0],1,2),
        (tetrahedron,1,1), (four_paths,2,1), (four_paths,1,2),
        (Graph(2,[(0,1)]*4),0,1), (Graph(6,k33),1,1),
        (Graph(2,[(0,1)]*5),0,1), (Graph(7,k33+[(0,6),(3,6)]),1,1),
        (Graph(2,[(0,1)]*6),0,1),
    ]


def exact_points():
    records = []
    all_marks = 0
    missing_contacts = 0
    for index, (graph,H,T) in enumerate(inputs()):
        rng = random.Random(95000+index)
        sources = [[F(rng.randrange(-4,5),rng.randrange(1,4)) for _ in range(H)]
                   for _ in range(graph.nv-1)]
        momenta = [[F(rng.randrange(-4,5),rng.randrange(1,4)) for _ in range(T)]
                   for _ in range(graph.nv-1)]
        words = [()]
        if H:
            words += [((0,0),)*2, ((0,0),(graph.ne-1,H-1),(1,0))]
        points = [[F(e+2,e+1) for e in range(graph.ne)],
                  [F(1+(3*e+index)%5,1+(e%2)) for e in range(graph.ne)]]
        coefficients = []
        for point in points:
            bare = grounded_data(graph,sources,momenta,point,H,T)
            if bare != grounded_data(graph,sources,momenta,point,H,T,contacts=False):
                missing_contacts += 1
            for word in words:
                expected = grounded_data(graph,sources,momenta,point,H,T,word)
                kernel = ExactFourierBoundary(graph,sources,momenta,H=H,T=T,
                                             cutoffs=(1,F(9,8)),word=word,method="circuit")
                marks = range(graph.ne) if graph.loops <= 2 else (0,graph.ne-1)
                for mark in marks:
                    actual = kernel.point_data(point,marked=mark)
                    assert actual == expected,(index,word,mark,actual,expected)
                    all_marks += 1
                coefficients.append([str(x) for x in expected])
        records.append({"index":index,"loops":graph.loops,"H":H,"T":T,"nv":graph.nv,
                        "edges":graph.edges,"sources":[list(map(str,row)) for row in sources],
                        "momenta":[list(map(str,row)) for row in momenta],
                        "word_count":len(words),"exact_density_data":coefficients})
        print(f"Original graph {index}: {graph.loops} loops, H={H}, T={T}; exact grounded controls passed",flush=True)
    assert missing_contacts >= 6
    return {"graphs":records,"original_marked_cofactors":all_marks,
            "contact_omission_mutations_detected":missing_contacts}


def primitive(start, degree):
    # Independently integrate -4 exp(-2) exp(u^2) by alternating Taylor
    # bounds of exp(-(2-u^2)); endpoints are rational here.
    result = F(0)
    for j in range(degree+1):
        moment = sum(F(comb(j,k)*2**(j-k)*(-1)**k,2*k+1)*(1-start**(2*k+1))
                     for k in range(j+1))
        result -= F(4*(-1)**j,factorial(j))*moment
    return result


def integrals():
    graph = polygon(2)
    finite = evaluate_bulk(graph,None,H=0,T=1,momenta=[[1]],boundary_cutoffs=(2,14),
                           fourier_options={"method":"circuit"})
    analytic = [primitive(F(1,2),j) for j in (20,21)]
    bounds = []
    previous = None
    for level in (0,2,4,6,8):
        lo,hi = finite.interval(level,bits=52)
        assert lo < analytic[0] < analytic[1] < hi
        if previous is not None:
            assert hi-lo < previous
        previous = hi-lo
        bounds.append({"level":level,"lower":str(lo),"upper":str(hi)})
    adaptive = finite.enclose(F(1,100),max_cells=10000)
    assert adaptive.upper-adaptive.lower <= F(1,100)
    assert adaptive.lower < analytic[0] < analytic[1] < adaptive.upper
    # Retaining just one of the symmetric faces gives half the answer and
    # is rejected by the independent primitive.
    assert not adaptive.lower <= (analytic[0]+analytic[1])/4 <= adaptive.upper

    infinite = evaluate_bulk(graph,None,H=0,T=1,momenta=[[1]],boundary_cutoffs=(2,None),
                             fourier_options={"method":"circuit"})
    full_analytic = [primitive(F(0),j) for j in (20,21)]
    unbounded = infinite.enclose(F(1,8),max_cells=20000)
    assert unbounded.lower < full_analytic[0] < full_analytic[1] < unbounded.upper
    assert unbounded.upper-unbounded.lower <= F(1,8)
    assert unbounded.tail_bound*2 <= F(1,32)

    # A forced polynomial budget failure must produce a complete circuit
    # object and the same finite integral, not an empty or partial answer.
    fallback = evaluate_bulk(graph,None,H=0,T=1,momenta=[[1]],boundary_cutoffs=(2,14),
                             polynomial_options={"max_terms":1,"max_total_terms":1,"max_minors":1})
    lo,hi = fallback.interval(4,bits=52)
    assert fallback.method == "circuit" and fallback.fallback_reason
    assert lo < analytic[0] < analytic[1] < hi
    try:
        finite.enclose(F(1,10**8),max_cells=1)
    except FourierBoundaryBudgetExceeded:
        pass
    else:
        raise AssertionError("an incomplete boundary was accepted")

    return {"finite_primitive_bounds":list(map(str,analytic)),"finite_refinements":bounds,
            "finite_requested_width":"1/100","finite_attained_width":str(adaptive.upper-adaptive.lower),
            "finite_cells":adaptive.cells,"unbounded_primitive_bounds":list(map(str,full_analytic)),
            "unbounded_lower":str(unbounded.lower),"unbounded_upper":str(unbounded.upper),
            "unbounded_requested_width":"1/8","unbounded_cells":unbounded.cells,
            "unbounded_cutoff":str(unbounded.upper_cutoff),"unbounded_tail":str(unbounded.tail_bound),
            "polynomial_budget_fallback":True,"missing_face_mutation_detected":True,
            "incomplete_grid_rejected":True}


def polynomial_and_cells():
    rows = []
    for graph,H,T in inputs()[:8]:
        sources = [[F(2*v-a+1,3) for a in range(H)] for v in range(graph.nv-1)]
        momenta = [[F(v*v+a+1,5) for a in range(T)] for v in range(graph.nv-1)]
        word = ((0,0),(graph.ne-1,H-1)) if H else ()
        circuit = ExactFourierBoundary(graph,sources,momenta,H=H,T=T,cutoffs=(1,F(17,16)),
                                       word=word,method="circuit")
        polynomial = FourierBulkKernel(graph,sources,momenta,H=H,T=T)
        numerator,power = polynomial.inserted(word)
        point = [F(2*e+3,e+2) for e in range(graph.ne)]
        converted = list(map(_q,point))
        u = rational(polynomial.U(*converted))
        expected = (rational(numerator(*converted))/u**int(power),
                    u if power.denominator==2 else F(1),
                    rational(polynomial.energy_numerator(*converted))/u)
        assert circuit.point_data(point) == expected
        lower = [F(1) for _ in graph.edges]
        upper = [F(17,16) for _ in graph.edges]
        box = circuit.density_interval(lower,upper,bits=64)
        for times in (lower,[(a+b)/2 for a,b in zip(lower,upper)],upper):
            coefficient,radicand,energy = grounded_data(graph,sources,momenta,times,H,T,word)
            exact = _Interval.exact(coefficient)*_exp_minus(energy,96)/_sqrt_bounds(radicand,96)
            assert box.lower <= exact.lower <= exact.upper <= box.upper
        rows.append({"edges":graph.ne,"H":H,"T":T,"word_length":len(word),
                     "point_data":list(map(str,expected)),"cell_lower":str(box.lower),"cell_upper":str(box.upper)})
    return {"polynomial_points":rows,"independent_points_inside_cells":3*len(rows)}


def nonzero_complete_boundaries():
    tetrahedron = Graph(5,[(0,4),(1,4),(0,2),(0,3),(1,2),(1,3),(2,3)])
    theta_graph = theta(3,2,2)[0]
    examples = [(tetrahedron,1,1,[[1],[2],[-1],[-3]],[[2],[1],[0],[2]],()),
                (theta_graph,1,2,[[F(2*v+1,3)] for v in range(theta_graph.nv-1)],
                 [[F(v*v+a+1,50) for a in range(2)] for v in range(theta_graph.nv-1)],((0,0),(0,0)))]
    rows = []
    for graph,H,T,sources,momenta,word in examples:
        limit = F(1048577,1048576)
        circuit = ExactFourierBoundary(graph,sources,momenta,H=H,T=T,cutoffs=(1,limit),
                                       word=word,method="circuit")
        lower,upper = circuit.interval(0,bits=96)
        polynomial = FourierBulkKernel(graph,sources,momenta,H=H,T=T)
        other_lower,other_upper = polynomial.interval(1,limit,word=word,bits=96)
        assert max(lower,other_lower) <= min(upper,other_upper)
        assert upper < 0 or lower > 0
        assert (other_upper < 0) == (upper < 0)
        rows.append({"nv":graph.nv,"edges":graph.edges,"loops":graph.loops,"H":H,"T":T,
                     "sources":[list(map(str,row)) for row in sources],
                     "momenta":[list(map(str,row)) for row in momenta],"word":word,
                     "epsilon":"1","upper_cutoff":str(limit),"complete_faces":graph.ne,
                     "circuit_lower":str(lower),"circuit_upper":str(upper),
                     "polynomial_lower":str(other_lower),"polynomial_upper":str(other_upper)})
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    result = {"exact_points":exact_points(),"polynomial_and_cells":polynomial_and_cells(),
              "integrals":integrals(),"nonzero_complete_boundaries":nonzero_complete_boundaries()}
    encoded = json.dumps(result,indent=2,sort_keys=True)+"\n"
    destination = HERE/"checks.json"
    if args.write:
        destination.write_text(encoded)
    else:
        assert destination.read_text() == encoded,"complete Fourier-boundary receipt changed"
    print("All original Fourier boundary controls agree exactly.",flush=True)


if __name__ == "__main__":
    main()
