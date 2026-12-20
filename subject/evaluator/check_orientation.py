"""Compare the signed density, the empty current Jacobian and the integrated edge."""

from fractions import Fraction as F
from itertools import product

from evaluate import cost_estimate, evaluate
from htk import Graph, brute, kernel_exact, kernel_numeric, oracle
from htk.bulk_kernels import evaluate_bulk
from htk.fibres import integrate_fibre
from htk.series import SeriesReduction


def trees():
    integrated = densities = fibres = wrong = 0
    for h, t, edge in product(range(6), range(2), [(0, 1), (1, 0)]):
        if h + t == 0:
            continue
        graph = Graph(2, [edge])
        chi = 1 if edge[0] == 0 else -1
        lam = [[2 * (i + 1) for i in range(h)]]
        reduction = SeriesReduction(graph, lam) if not t else None
        for power in range(4 if h else 1):
            word = [(0, h - 1)] * power
            powers = {word[0]: power} if power else {}
            moment = (chi * 2 * h) ** power
            wanted = chi ** (h + t) * moment
            assert kernel_exact(graph, lam, T=t, powers=powers) == wanted
            assert kernel_numeric(graph, lam, T=t, powers=powers) == (wanted, 0)
            bulk = evaluate_bulk(graph, lam, H=h, T=t, word=word)
            assert bulk.coefficients == {"1": wanted}
            dispatch = evaluate(graph, h, t, lam, word=word)
            assert dispatch.value == bulk.coefficients
            assert cost_estimate(graph, h, t, lam, word=word)["bound"]["operations"] == power + 1
            assert dispatch.evidence["tree_sign"] == chi ** (h + t)
            integrated += 1
            wrong += int(wanted != moment)
            for time in (F(1), F(3, 2), F(5, 7)):
                flow = brute.currents(graph, [time], lam)
                assert flow == [[chi * x for x in lam[0]]]
                density = brute.integrand(graph, [time], lam, T=t, powers=powers)
                assert density.rational() * time == wanted
                assert brute.jacobian_density(graph, [time], lam) * time == 1
                assert oracle.scaled_density_batch(graph, [[float(time)]], lam, t, powers=powers)[0] == wanted
                densities += 1
                if t:
                    d = brute.density(graph, [time], lam, T=1, kappa=[F(2, 3)], check_basic=True)
                    assert d.coeff * time == chi ** (h + t) and d.expo == time * F(4, 9)
                else:
                    assert reduction.density([time], powers) * time == wanted
                    assert integrate_fibre(reduction, [time], powers).value * time == wanted
                    fibres += 1
    assert wrong > 0
    print("integrated", integrated, "densities", densities, "fibres", fibres)
    print("mismatches if the empty-wedge orientation is dropped", wrong)


def two_vertices():
    # The legacy ratio-coordinate evaluator integrates the nonconstant form.
    counts = [0, 0]
    for n in range(1, 7):
        for reverse in (set(), {0}, {0, n}):
            graph = Graph(2, [(1, 0) if e in reverse else (0, 1) for e in range(n + 1)])
            for t in (0, 1):
                lam = None if t else [[F(-5, 3)]]
                word = [] if t else [(0, 0), (0, 0), (n, 0)]
                args = graph, 1 - t, t, lam
                direct = evaluate(*args, word=word, rss_limit=None)
                reduced = evaluate(*args, word=word, method="series-parallel", rss_limit=None)
                assert direct.value == reduced.value, (graph, direct, reduced)
                assert cost_estimate(*args, word=word)["route"] == direct.method
                counts[t] += 1
    print("closed vs ratio coordinates, holomorphic", counts[0], "worldline", counts[1])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    trees()
    two_vertices()
