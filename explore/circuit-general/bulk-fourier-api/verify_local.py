"""Independent original-local normalization, homogeneity and integral controls."""

from fractions import Fraction as F
from math import prod
from pathlib import Path
import argparse
import json
import sys

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT / "code"))
from htk import brute
from htk.bulk_fourier_boundary import ExactFourierBoundary, ExactLocalFourierKernel, FourierBoundaryBudgetExceeded
from htk.bulk_kernels import evaluate_bulk
from htk.bulk_momentum import _sqrt_bounds
from htk.forest_cubes import _Interval
from htk.graph import Graph, banana, theta


def pi_bounds(terms=32):
    def arctangent(denominator):
        value = sum((F((-1)**j, (2*j+1)*denominator**(2*j+1))
                     for j in range(terms)), F(0))
        other = value+F((-1)**terms, (2*terms+1)*denominator**(2*terms+1))
        return min(value, other), max(value, other)
    lower5, upper5 = arctangent(5)
    lower239, upper239 = arctangent(239)
    return 16*lower5-4*upper239, 16*upper5-4*lower239


def density_checks():
    k33 = Graph(6, [(a,b) for a in range(3) for b in range(3,6)])
    fixtures = [(banana(3),0), (theta(2,2,1)[0],1),
                (theta(3,2,2)[0],2), (theta(3,3,3)[0],3),
                (k33,1), (banana(5),0),
                (banana(3).permute_edges([1,0,2]).reverse_edges([0]),0)]
    rows, count, marks, nonzero, scaled_count, cell_count = [],0,0,0,0,0
    for graph,H in fixtures:
        sources = [[F((v+1)**(a+1)-2*a, 2*v+a+1) for a in range(H)]
                   for v in range(graph.nv-1)]
        words = [()]
        if H:
            words += [((0,0),)*2, ((0,0),(graph.ne-1,H-1),(1,0))]
        for word in words:
            local = ExactLocalFourierKernel(graph,sources,H=H,word=word)
            original_marks = ExactFourierBoundary(
                graph,sources,[[0] for _ in range(graph.nv-1)],
                H=H,T=1,cutoffs=(1,None),word=word,method="circuit")
            phase = (-1)**(graph.loops//2)
            points = [[F(e+2,e+1) for e in range(graph.ne)],
                      [F(1+(3*e+H)%5,1+e%2) for e in range(graph.ne)]]
            values = []
            for point in points:
                currents = brute.currents(graph,point,sources)
                expected = brute.density(graph,point,sources,T=1,check_basic=True).scaled(
                    prod(currents[e][a] for e,a in word))
                for marked in range(graph.ne):
                    coefficient,radicand,energy = original_marks.point_data(point,marked=marked)
                    assert energy == 0
                    assert brute.Density(phase*coefficient,radicand).same_as(expected)
                    marks += 1
                coefficient,radicand,energy = local.boundary.point_data(point)
                assert energy == 0
                assert brute.Density(phase*coefficient,radicand).same_as(expected)
                values.append([str(expected.coeff),str(expected.radicand)])
                count += 1
                nonzero += expected.coeff != 0
                scale = F(7,3)
                coefficient,radicand,energy = local.boundary.point_data([scale*x for x in point])
                scaled = brute.Density(phase*coefficient,radicand).scaled(scale**graph.ne)
                assert scaled.same_as(expected)
                scaled_count += 1
                upper = [F(17,16)*x for x in point]
                bounds = local.boundary.density_interval(point,upper,bits=96)
                lower_local,upper_local = local._real_bounds(bounds.lower,bounds.upper)
                exact = _Interval.exact(expected.coeff)/_sqrt_bounds(expected.radicand,128)
                assert lower_local <= exact.lower <= exact.upper <= upper_local
                cell_count += 1
            assert local.original_word == word
            assert local.boundary.polynomial is None
            rows.append({"edges":graph.edges,"loops":graph.loops,"H":H,
                         "sources":[list(map(str,row)) for row in sources],
                         "word":word,"point_data":values,"phase":phase})
    assert nonzero > 0
    return {"cases":rows,"complete_densities":count,"marked_comparisons":marks,
            "adaptive_cofactor_comparisons":count,
            "nonzero_densities":nonzero,"homogeneity_comparisons":scaled_count,
            "exact_points_in_interval_cells":cell_count}


def integral_check():
    # Original Pfaffian density is 1/[2(t0*t1+t0*t2+t1*t2)^(3/2)].
    # In the chart t2=1, integrating t0 gives 1/[(1+t1)*sqrt(t1)].
    # The substitution t1=u^2 gives 2 integral_0^infty du/(1+u^2)=pi.
    local = evaluate_bulk(banana(3),[[]],H=0,T=1,route="circuit",
                          polynomial_options={"max_terms":1,"max_total_terms":1,"max_minors":1})
    assert isinstance(local,ExactLocalFourierKernel)
    reference = evaluate_bulk(banana(3),[[]],H=0,T=1)
    assert dict(reference.coefficients) == {"pi^1":F(1)}
    result = local.enclose(8,max_level=2,max_cells=100000)
    lower_pi,upper_pi = pi_bounds()
    assert 0 < result.lower <= lower_pi <= upper_pi <= result.upper
    assert result.upper-result.lower <= 8
    assert result.phase_power == 0 and result.method == "local-circuit"
    assert local.boundary.polynomial is None
    # Omitting the Fourier phase gives a strictly negative interval.
    assert -result.lower < 0 < lower_pi
    with_failure = False
    try:
        local.interval(0,upper_cutoff=2,max_cells=1)
    except FourierBoundaryBudgetExceeded:
        with_failure = True
    assert with_failure
    zero = ExactLocalFourierKernel(theta(2,2,1)[0],[[0],[0],[0]],H=1,
                                   word=((0,0),(1,0),(1,0)))
    rows = list(zero.terms(2))
    assert len(rows) == 3 and all(row.lower == row.upper == row.partial_sum == 0 for row in rows)
    return {"original_exact_integral":"pi", "proof":"two direct positive one-dimensional integrals",
            "phase":-1,"requested_width":"8","lower":str(result.lower),"upper":str(result.upper),
            "actual_width":str(result.upper-result.lower),"level":result.level,"bits":result.bits,
            "cells":result.cells,"upper_cutoff":str(result.upper_cutoff),
            "tail_bound":str(result.tail_bound),"strictly_positive":True,
            "missing_phase_detected":True,"incomplete_grid_rejected":True,
            "zero_word_series_levels":len(rows)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    result = {"density":density_checks(),"local_integral":integral_check()}
    encoded = json.dumps(result,indent=2,sort_keys=True)+"\n"
    destination = HERE/"local-checks.json"
    if args.write:
        destination.write_text(encoded)
    else:
        assert destination.read_text() == encoded,"complete local-kernel receipt changed"
    print("All original local density, homogeneity, phase and integral controls agree exactly.")


if __name__ == "__main__":
    main()
