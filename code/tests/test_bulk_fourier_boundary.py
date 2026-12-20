"""Integration and failure controls for the unified original Fourier API."""

from fractions import Fraction as F
from pathlib import Path
import sys
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from htk.bulk_fourier_boundary import ExactFourierBoundary, ExactLocalFourierKernel, FourierBoundaryBudgetExceeded
from htk.bulk_kernels import evaluate_bulk
from htk.graph import Graph, polygon, theta


class FourierBoundaryChecks(unittest.TestCase):
    def test_dispatch_preserves_the_local_value_and_return_type(self):
        graph = theta(2,2,1)[0]
        sources = [[1],[2],[-1]]
        word = ((0,0),(1,0),(1,0))
        old = evaluate_bulk(graph,sources,H=1,T=1,word=word)
        new = evaluate_bulk(graph,sources,H=1,T=1,word=word,momenta=[[2],[-3],[1]])
        self.assertIs(type(old),type(new))
        self.assertEqual(dict(old.coefficients),dict(new.coefficients))
        for momenta in ([[1],[1],[1],[0]],[[1.0],[0],[0]],{7:[1]}):
            with self.assertRaises((TypeError,ValueError)):
                evaluate_bulk(graph,sources,H=1,T=1,momenta=momenta)

    def test_no_global_numerator_is_required(self):
        boundary = evaluate_bulk(polygon(2),None,H=0,T=1,momenta=[[1]],boundary_cutoffs=(2,14),
                                 polynomial_options={"max_terms":1,"max_total_terms":1,"max_minors":1})
        self.assertIsInstance(boundary,ExactFourierBoundary)
        lower,upper = boundary.interval(6,bits=48)
        self.assertEqual(boundary.method,"circuit")
        self.assertIsNone(boundary.polynomial)
        self.assertTrue(boundary.fallback_reason)
        self.assertLess(lower,F(-496769616816,10**12))
        self.assertGreater(upper,F(-496769616815,10**12))
        self.assertLess(upper,0)

    def test_exact_tolerance_and_every_face(self):
        boundary = evaluate_bulk(polygon(2),None,H=0,T=1,momenta=[[1]],boundary_cutoffs=(2,14),
                                 fourier_options={"method":"circuit"})
        answer = boundary.enclose(F(1,100),max_cells=2000)
        self.assertLessEqual(answer.upper-answer.lower,F(1,100))
        self.assertEqual(answer.cells,2*(1 << answer.level))
        self.assertEqual(answer.phase_power,1)
        self.assertEqual(answer.tail_bound,0)
        self.assertLess(answer.upper,F(-49,100))
        self.assertGreater(answer.lower,F(-51,100))
        with self.assertRaises(FourierBoundaryBudgetExceeded):
            boundary.interval(1,max_cells=3)
        with self.assertRaises(FourierBoundaryBudgetExceeded):
            boundary.enclose(F(1,10**9),max_level=0)

    def test_infinite_tail_retains_original_word_bound(self):
        graph = theta(2,2,1)[0]
        args = dict(H=1,T=1,momenta=[[2],[-3],[1]],boundary_cutoffs=(1,None),
                    fourier_options={"method":"circuit"})
        bare = evaluate_bulk(graph,[[1],[2],[-1]],**args)
        repeated = evaluate_bulk(graph,[[1],[2],[-1]],word=((0,0),(1,0),(1,0)),**args)
        self.assertEqual(repeated.tail_bound(16**4),64*bare.tail_bound(16**4))
        self.assertEqual(bare.tail_bound(16**4),bare.tail_bound(1)/16)
        with self.assertRaises(ValueError):
            bare.interval(0)
        self.assertEqual(bare.original_current_slots,())
        self.assertEqual(repeated.original_current_slots,((0,0),(1,0),(1,0)))

    def test_root_row_and_original_edge_words_are_checked(self):
        graph = polygon(3)
        args = dict(H=1,T=1,boundary_cutoffs=(1,F(9,8)),fourier_options={"method":"circuit"})
        full = evaluate_bulk(graph,[[1],[2],[-3]],momenta=[[2],[-1],[-1]],**args)
        sparse = evaluate_bulk(graph,{0:[1],1:[2],2:[-3]},momenta={0:[2],1:[-1],2:[-1]},**args)
        self.assertEqual(full.point_data([1,2,3]),sparse.point_data([1,2,3]))
        for word in (((3,0),),((-1,0),),((0,1),),((True,0),)):
            with self.assertRaises((TypeError,ValueError)):
                evaluate_bulk(graph,[[1],[2]],momenta=[[2],[-1]],word=word,**args)
        with self.assertRaises(ValueError):
            evaluate_bulk(Graph(2,[(0,1)]),[[1]],H=1,T=1,momenta=[[1],[1]],boundary_cutoffs=(1,2))
        with self.assertRaises(ValueError):
            evaluate_bulk(graph,[[1],[2]],H=1,T=1,fourier_options={"method":"circuit"})

    def test_single_edge_face_is_a_point(self):
        # The one-time boundary has mass one. The Fourier phase damps
        # it by exp(-1) and reversing the current changes the word's sign.
        for edge, sign in [((0,1),1), ((1,0),-1)]:
            for limit in (1,2,None):
                r = evaluate_bulk(Graph(2,[edge]),[[1]],H=1,T=1,momenta=[[1]],
                                  word=((0,0),),boundary_cutoffs=(1,limit))
                self.assertEqual(r.point_data([1]), (sign,1,1))
                self.assertEqual(r.tail_bound(1), 0)
                enc = r.enclose(F(1,10**12), max_cells=1)
                self.assertEqual(enc.cells,1)
                self.assertLessEqual(enc.upper-enc.lower,F(1,10**12))
                # Alternating Taylor bounds for exp(-1).
                from math import factorial
                upper = sum(F((-1)**k,factorial(k)) for k in range(33))
                lower = upper - F(1,factorial(33))
                self.assertLessEqual(enc.lower,min(sign*lower,sign*upper))
                self.assertGreaterEqual(enc.upper,max(sign*lower,sign*upper))

    def test_local_original_circuit_survives_a_global_numerator_limit(self):
        graph = theta(2,2,1)[0]
        word = ((0,0),(1,0),(1,0))
        sources = [[1],[2],[-1]]
        complete = evaluate_bulk(graph,sources,H=1,T=1,word=word,route="periods",
                                 polynomial_options={"max_terms":1,"max_total_terms":1,"max_minors":1})
        self.assertIsInstance(complete,ExactLocalFourierKernel)
        self.assertEqual(complete.original_word,word)
        self.assertEqual(complete.original_sources,tuple(tuple(map(F,row)) for row in sources))
        self.assertEqual(complete.phase_power,0)
        self.assertEqual(complete._phase,-1)
        self.assertTrue(complete.reason)
        self.assertIsNone(complete.boundary.polynomial)
        with self.assertRaises(FourierBoundaryBudgetExceeded):
            complete.interval(0,upper_cutoff=2,max_cells=1)
        zero = evaluate_bulk(graph,[[0],[0],[0]],H=1,T=1,word=word,route="circuit")
        row = zero.enclose(F(1,10**20))
        self.assertEqual((row.lower,row.upper),(0,0))
        self.assertEqual(row.phase_power,0)


if __name__ == "__main__":
    unittest.main()
