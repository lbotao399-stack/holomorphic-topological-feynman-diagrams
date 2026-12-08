"""Exact rational determinant and ranks of the five-probe three-loop minor (rows of verify/v_rank.py)."""
import sys, time
from pathlib import Path
from fractions import Fraction
V = Path(__file__).resolve().parents[1] / 'verify'
sys.path.insert(0, str(V))
import random
import numpy as np
from sympy import Matrix, Rational, factorint
from vops import Op, pair, so_n

t0 = time.time()
dim, structure = so_n(5)
rng = random.Random(3)
operator = [(('O', k), 'b') for k in range(4)]
colours = {tag: [rng.randint(-2, 2) for _ in range(dim)] for tag, _ in operator}
cache = {}
rows = []
for probe in range(5):
    types = ['c'] * 4 + ['g1', 'g2'] if probe < 3 else ['c'] * 5 + ['b']
    vectors = np.array([[rng.randint(-2, 2) for _ in range(dim)] for _ in types])
    momenta = [[rng.randint(-4, 4) for _ in range(3)] for _ in types]
    def anticommutator(first, second):
        a, b = Op(first, 'u'), Op(second, 'd')
        args = operator, colours, {}, (types, vectors, momenta), dim, structure, cache
        return pair([a, b], *args) + pair([b, a], *args)
    row = [anticommutator('q0', g) for g in ('G1', 'G2', 'G3', 'G4', 'G5')]
    rhs = -(anticommutator('box', 'A') + anticommutator('box', 'B')) / 4
    rows.append([Rational(x.numerator, x.denominator) if isinstance(x, Fraction) else Rational(x) for x in row + [rhs]])
    print('probe', probe + 1, *rows[-1], flush=True)
M = Matrix(rows)
A, b = M[:, :5], M[:, 5]
w = Matrix([Rational(-1, 2), Rational(1, 2), -1, Rational(1, 8), Rational(-1, 2)])
assert A * w == b
d = A.det()
print('exact det of 5x5 minor:', d)
print('numerator factors:', factorint(d.p), 'denominator factors:', factorint(d.q))
print('det mod 101 =', d.p * pow(d.q, -1, 101) % 101)
print('rank', A.rank(), 'augmented rank', M.rank())
print('unique solution', list(A.LUsolve(b)))
print('total %.0fs' % (time.time() - t0))
