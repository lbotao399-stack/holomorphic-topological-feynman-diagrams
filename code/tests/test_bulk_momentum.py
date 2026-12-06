"""Exact controls for the Fourier heat-boundary evaluator."""
from fractions import Fraction
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from htk.bulk_momentum import FourierBulkKernel, ultraviolet_kernel
from htk.graph import Graph, polygon, theta
from htk.topological_polynomial import BulkPolynomial, BulkPolynomialBudgetExceeded, rational


class BulkMomentumChecks(unittest.TestCase):
    def test_grounded_forms_use_every_mark(self):
        for graph, H, T in ((polygon(2), 0, 1), (polygon(3), 1, 1), (polygon(3), 0, 2),
                            (theta(2, 2, 1)[0], 1, 1), (theta(2, 2, 1)[0], 0, 2),
                            (polygon(4), 0, 3)):
            with self.subTest(graph=graph.name, H=H, T=T):
                hol = [[5-2*v+i for i in range(H)] for v in range(graph.nv-1)]
                real = [[v+2*i+int(v == i) for i in range(T)] for v in range(graph.nv-1)]
                kernel = FourierBulkKernel(graph, hol, real, H=H, T=T)
                self.assertEqual((kernel.H, kernel.T, kernel.phase_power), (H, T, graph.loops*T%4))
                self.assertTrue(kernel.numerator)
                self.assertTrue(kernel.check_at([Fraction(e+2, e+1) for e in range(graph.ne)]))

    def test_zero_momentum_and_original_insertions(self):
        graph = theta(2, 2, 1)[0]
        sources = [[1], [2], [-1]]
        zero = FourierBulkKernel(graph, sources, {}, H=1)
        reference = BulkPolynomial(graph, sources, H=1, T=1)
        times = [2, 4, 1, 3, 5]
        self.assertFalse(zero.energy_numerator)
        for word in ((), ((0, 0),), ((1, 0), (1, 0), (0, 0))):
            p, q = zero.inserted(word)
            expected, power = reference.inserted(word)
            shift = q-power
            self.assertEqual(shift.denominator, 1)
            self.assertEqual(-rational(p(*times)),
                             rational(expected(*times))*rational(zero.U(*times))**int(shift))
        self.assertFalse(FourierBulkKernel(polygon(3), [[1], [2]], {}, H=1).numerator)
        self.assertFalse(FourierBulkKernel(graph, None, {}, H=0, T=2).numerator)

    def test_edge_reversal_and_permutation(self):
        graph = theta(2, 2, 1)[0]
        sources, momenta = [[1], [2], [-1]], [[2], [-3], [1]]
        times = [1, 3, 2, 4, 5]
        word = ((0, 0), (1, 0), (1, 0))
        order = [1, 0, 2, 3, 4]
        kernel = FourierBulkKernel(graph, sources, momenta, H=1)
        for other, t, slots in (
            (graph.reverse_edges([0]), times, word),
            (graph.permute_edges(order), [times[e] for e in order],
             tuple((order.index(e), i) for e, i in word)),
        ):
            transformed = FourierBulkKernel(other, sources, momenta, H=1)
            actual, power = transformed.inserted(slots)
            expected, q = kernel.inserted(word)
            self.assertEqual(power, q)
            self.assertEqual(actual(*t), -expected(*times))
            self.assertEqual(transformed.energy_numerator(*t), kernel.energy_numerator(*times))
            lo, hi = kernel.interval(1, Fraction(9, 8), word=word)
            self.assertEqual(transformed.interval(1, Fraction(9, 8), word=slots), (-hi, -lo))

    def test_tree_and_zero_cutoff_width(self):
        edge = Graph(2, [(0, 1)])
        value = ultraviolet_kernel(edge, [[3]], [[2]], H=1, T=1, word=((0, 0),)*2)
        self.assertEqual(dict(value.coefficients), {"1": 9})
        kernel = FourierBulkKernel(polygon(2), None, [[1]], H=0)
        self.assertEqual(kernel.interval(2, 2), (0, 0))
        self.assertEqual(kernel.tail_bound(1, 16**4), Fraction(1, 2))

    def test_exact_inputs_and_complete_budgets(self):
        graph = polygon(3)
        for bad in ([[1], [1], [0]], [[1], [0, 0]], {3: [1]}, [[1.0], [0]]):
            with self.assertRaises((ValueError, TypeError)):
                ultraviolet_kernel(graph, [[1], [2]], bad, H=1, T=1)
            with self.assertRaises((ValueError, TypeError)):
                FourierBulkKernel(graph, [[1], [2]], bad, H=1)
        with self.assertRaises(ValueError):
            FourierBulkKernel(Graph(3, [(0, 1), (0, 1), (1, 2)]), [[1], [1]], {}, H=1)
        kernel = FourierBulkKernel(graph, [[1], [2]], [[3], [4]], H=1)
        for word in (((0, 1),), ((3, 0),), ((-1, 0),)):
            with self.assertRaises(ValueError):
                kernel.interval(1, 1, word=word)
        for cutoffs in ((0, 1), (2, 1), (1.0, 2)):
            with self.assertRaises((ValueError, TypeError)):
                kernel.interval(*cutoffs)
        for options in ({"subdivisions": 0}, {"bits": False}, {"max_cells": 0}):
            with self.assertRaises((ValueError, TypeError)):
                kernel.interval(1, 2, **options)
        with self.assertRaises(BulkPolynomialBudgetExceeded):
            kernel.interval(1, 2, subdivisions=2, max_cells=11)
        for option in ("max_terms", "max_total_terms", "max_minors"):
            with self.assertRaises(BulkPolynomialBudgetExceeded):
                FourierBulkKernel(graph, [[1], [2]], [[3], [4]], H=1, **{option: 1})


if __name__ == "__main__":
    unittest.main()
