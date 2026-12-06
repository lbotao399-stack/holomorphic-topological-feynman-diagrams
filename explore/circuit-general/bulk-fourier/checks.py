"""Replay the marked Fourier integral, the sector margins and the K3,3 current."""
from fractions import Fraction as F
from itertools import combinations
from math import ceil, comb, factorial, floor, prod
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "code"))
from htk import brute
from htk.bulk_momentum import FourierBulkKernel, ultraviolet_kernel
from htk.graph import Graph, polygon
from htk.linalg import det, shuffle_sign
from htk.spred import NotSeriesParallel, sp_reduce


def bigon_integral(start, degree):
    # -4 times the integrated Taylor polynomial of exp(-(2-u^2)).
    result = F(0)
    for j in range(degree+1):
        moment = sum(comb(j, k)*2**(j-k)*(-1)**k*(1-start**(2*k+1))/(2*k+1)
                     for k in range(j+1))
        result -= 4*F((-1)**j, factorial(j))*moment
    return result


def bigon():
    kernel = FourierBulkKernel(polygon(2), None, [[1]], H=0)
    assert kernel.phase_power == 1 and kernel.power == F(3, 2)
    assert kernel.numerator == -1 and kernel.energy_numerator == prod(kernel.times)
    analytic = [bigon_integral(F(1, 2), j) for j in (20, 21)]
    assert 0 < analytic[1]-analytic[0] < F(1, 10**14)
    lo, hi = -3, 0
    for count in (1, 4, 16, 64, 256):
        left, right = kernel.interval(2, 14, subdivisions=count, bits=52)
        assert lo < left < analytic[0] < analytic[1] < right < hi
        lo, hi = left, right
    for lower_endpoint in (F(1, 2), F(1, 16), F(1, 512)):
        L = (2/lower_endpoint)**2-2
        assert (bigon_integral(lower_endpoint, 21)-bigon_integral(F(0), 20)
                < kernel.tail_bound(2, L))
    print("Bigon analytic endpoints, rounded outwards at 10^-12:",
          floor(analytic[0]*10**12), ceil(analytic[1]*10**12))


def sector_margins(graph, dimension):
    edges = set(range(graph.ne))
    incidence = graph.incidence()
    trees = [set(t) for t in combinations(edges, graph.nv-1) if det([incidence[e] for e in t])]
    margins = []
    for size in range(1, graph.ne):
        for selected in combinations(edges, size):
            subgraph = Graph(graph.nv, [graph.edges[e] for e in selected])
            cycles = size-len(subgraph.spanning_tree(strict=False))
            assert min(len(set(selected)-tree) for tree in trees) == cycles
            margins.append(F(size-dimension*cycles, 2))
    assert min(margins) == F(1, 2)
    return len(margins)


def tetrahedron():
    graph = Graph(5, [(0, 4), (1, 4), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)])
    try:
        sp_reduce(graph, D=2)
    except NotSeriesParallel:
        pass
    else:
        raise AssertionError("the subdivided tetrahedron was classified as series-parallel")
    hol, real = [[1], [2], [-1], [-3]], [[2], [1], [0], [2]]
    kernel = FourierBulkKernel(graph, hol, real, H=1)
    unit = [1]*7
    assert (kernel.phase_power, kernel.power, kernel.U(*unit), kernel.numerator(*unit),
            kernel.energy_numerator(*unit)) == (3, F(9, 2), 24, -1760, 340)
    assert kernel.check_at(unit) and kernel.check_at([2, 1, 1, 3, 1, 4, 1])
    lo, hi = kernel.interval(1, F(5, 4), bits=64)
    assert -F(6, 10**12) < lo < hi < -F(3, 10**15)
    assert not ultraviolet_kernel(graph, hol, real, H=1, T=1).coefficients
    print("Tetrahedron finite integral, rounded outwards at 10^-24:",
          floor(lo*10**24), ceil(hi*10**24), "proper subsets:", sector_margins(graph, 2))


def k33_fourier_coefficients(graph, times, hol, real):
    # Work in the reverse Kruskal tree and in the grounded vertex Gaussian.
    order = list(reversed(range(graph.ne)))
    tree = [order[e] for e in graph.permute_edges(order).spanning_tree()]
    cycles = graph.cycle_matrix(tree)
    incidence, response = graph.incidence(), brute.response(graph, times)
    covariance = [[sum(x*y for x, y in zip(row, incidence[f]))/(2*times[f])
                   for f in range(graph.ne)] for row in response]
    u = brute.symanzik_U(graph, times, cycles)
    y = [row[0] for row in brute.currents(graph, times, hol)]
    mean = [row[0] for row in brute.currents(graph, times, real)]

    def minor(edges):
        return det([[row[e] for e in edges] for row in cycles])

    all_marks = []
    for mark in range(graph.ne):
        columns = [e for e in range(graph.ne) if e != mark]
        result = [F(0)]*3
        for slots in combinations(range(8), 4):
            top = [columns[i] for i in slots]
            rest = [e for e in columns if e not in top]
            factor = (shuffle_sign(slots, 8)*minor(top)*minor(rest)*prod(y[e] for e in rest)
                      * (-1)**mark*y[0]/(times[mark]*u))
            if not factor:
                continue
            e, f, g, h = top
            result[0] += factor*(covariance[e][f]*covariance[g][h]
                                 + covariance[e][g]*covariance[f][h]
                                 + covariance[e][h]*covariance[f][g])
            for i, j in combinations(top, 2):
                k, l = [p for p in top if p not in (i, j)]
                result[1] -= factor*mean[i]*mean[j]*covariance[k][l]
            result[2] += factor*prod(mean[p] for p in top)
        all_marks.append(tuple(result))
    assert len(set(all_marks)) == 1
    constant, linear, quadratic = all_marks[0]
    for s in (0, 1, 2, -3):
        scalar = brute.density(graph, times, hol, T=1, kappa=[s*p[0] for p in real],
                               check_basic=True)
        assert scalar.coeff*y[0] == constant - s*s*linear + s**4*quadratic
        assert scalar.expo == s*s*sum(t*m*m for t, m in zip(times, mean))
    return all_marks[0]


def k33():
    previous = Path(__file__).resolve().parents[1] / "composite-topological-response"
    data = json.loads((previous / "integrated.json").read_text())
    graph = Graph(6, data["edges"])
    real = [[2], [-1], [3], [1], [-2]]
    hol = [[1], [-1], [0], [1], [0]]
    times = list(map(F, [1, 3, 2, 1, 2, 4, 3, 1, 2]))
    coefficients = k33_fourier_coefficients(graph, times, hol, real)
    assert coefficients == (-F(4625775, 11106697948772098), F(165740166900, 7824668704909943041),
                            -F(74849346000, 7824668704909943041))
    assert brute.symanzik_U(graph, times) == 1409
    mean = brute.currents(graph, times, real)
    assert sum(t*w[0]**2 for t, w in zip(times, mean)) == F(17491, 1409)
    value = ultraviolet_kernel(graph, hol, real, H=1, T=1, word=((0, 0),))
    assert dict(value.coefficients) == {"sqrtpi^4": F(2243, 4725), "sqrtpi^8": -F(121, 2520)}
    for sample in data["samples"]+data["extra"]:
        for i, target in enumerate(sample["targets"]):
            value = ultraviolet_kernel(graph, [[x] for x in sample["sources"]], real,
                                       H=1, T=1, word=((i-1, 0),) if i else ())
            assert dict(value.coefficients) == {k: F(c) for k, c in target["value"].items()}
    print("K3,3 zeroth, linear and quadratic radial coefficients times sqrt(U):",
          *coefficients, "proper subsets:", sector_margins(graph, 2))
    print("All 50 archived integrated outputs agree at nonzero Fourier momentum.")


if __name__ == "__main__":
    bigon()
    tetrahedron()
    k33()
