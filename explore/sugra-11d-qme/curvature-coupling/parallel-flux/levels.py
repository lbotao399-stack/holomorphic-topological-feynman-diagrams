"""Integral abelian levels, Maxwell masses and the radius Hessian test."""
from itertools import combinations
from math import gcd

import sympy as s
from sympy.matrices.normalforms import smith_normal_form

m, n, p = s.symbols("m n p")
pairs = tuple(combinations(range(4), 2))
periods = dict(zip(pairs, (m, n, p, -p, n, m)))


def reduce_on_shell(expr):
    return s.rem(s.expand(expr), p**2-m**2-n**2, p)


def main():
    level = s.zeros(4)
    for i, j in pairs:
        complement = tuple(sorted(set(range(4))-{i, j}))
        level[i, j] = level[j, i] = -periods[complement]
    flip = s.eye(4)[::-1, :]
    assert (level**2-2*p**2*s.eye(4)-2*m*n*flip).applyfunc(reduce_on_shell) == s.zeros(4)
    lam = s.Symbol("lambda")
    assert reduce_on_shell(level.charpoly(lam).as_expr()
                           - (lam**2-2*p**2)**2+4*m**2*n**2) == 0
    assert reduce_on_shell(level.det()-4*(p**4-m**2*n**2)) == 0
    adj = -2*s.Matrix([[m*n*p, m**3, n**3, -p**3],
                       [m**3, -m*n*p, p**3, n**3],
                       [n**3, p**3, -m*n*p, m**3],
                       [-p**3, n**3, m**3, m*n*p]])
    assert (level.adjugate()-adj).applyfunc(reduce_on_shell) == s.zeros(4)
    print("level", level.tolist())
    print("characteristic polynomial (lambda^2-2 p^2)^2-4 m^2 n^2")
    print("third minors", adj.tolist())
    count = 0
    for k in range(1, 256):
        for i in range(k+1):
            j = int(s.integer_nthroot(k*k-i*i, 2)[0])
            if i > j or i*i+j*j != k*k:
                continue
            matrix = level.subs({m: i, n: j, p: k})
            d = gcd(i, j)
            assert k % d == 0
            invariants = [abs(v) for v in smith_normal_form(matrix, domain=s.ZZ).diagonal()]
            assert invariants == [d, d, 2*d, 2*(k**4-i**2*j**2)//d**3]
            assert (12*i*i >= k*k) == (36*matrix.det() <= 133*k**4)
            if k == 65:
                print("periods", i, j, k, "Smith", invariants,
                      "vector squared masses", [6*(1+t*s.Rational(i*j, k*k)) for t in (-1, 1)])
            count += 1
    print("Smith and homogeneous BF checks", count)


if __name__ == "__main__":
    main()
