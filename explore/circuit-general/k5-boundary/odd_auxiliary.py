"""Strictly convergent Gaussian moments for the isolated odd-level K6 class."""

from collections import Counter
from fractions import Fraction
from functools import cache
from itertools import product
from math import comb, factorial, prod


def rising(x, k):
    return prod(x+i for i in range(k))


def transverse_pairings(n):
    return prod(range(1, n, 2))


@cache
def moment(q, j, k):
    """Integral of the longitudinal coordinate to j times the transverse square to k."""
    total = Fraction(0)
    for s in range(j//2+1):
        if q-3-s-k < 0:
            raise ValueError("The radial Gaussian moment fails strict convergence")
        a, b = 1+k+j-s, 1+k+s
        beta = Fraction(factorial(a-1)*factorial(b-1), factorial(a+b-1))
        total += (comb(j, 2*s) * rising(Fraction(1,2), s) * rising(Fraction(2*q-1,2), k)
                  * Fraction(factorial(q-3-s-k), factorial(q-2)**2) * beta)
    return total


@cache
def angular(q, a, b, c):
    if (a+b)%2 or (a+c)%2:
        return 0
    m = 2*q-1
    def denominator(n):
        return prod(m+2*i for i in range(n//2))
    total = Fraction(0)
    for j in range(a%2, min(a,b)+1, 2):
        pairs = comb(a,j)*comb(b,j)*factorial(j)*transverse_pairings(a-j)*transverse_pairings(b-j)
        total += Fraction(pairs*transverse_pairings(j+c), denominator(a+b)*denominator(j+c))
    return total


def distance_terms(k):
    # Powers of t_i, t_j, r_i^2, r_j^2, and y_i.y_j for one pair.
    terms = {(0,0,0,0,0): 1}
    for _ in range(k):
        updated = Counter()
        for (a,b,c,d,e), v in terms.items():
            updated[a+2,b,c,d,e] += v
            updated[a,b+2,c,d,e] += v
            updated[a+1,b+1,c,d,e] -= 2*v
            updated[a,b,c+1,d,e] += v
            updated[a,b,c,d+1,e] += v
            updated[a,b,c,d,e+1] -= 2*v
        terms = updated
    return tuple(terms.items())


def auxiliary(q):
    if q < 3 or q%2 != 1:
        raise ValueError("An odd integer q >= 3 is required")
    k = (q-3)//2
    beta = tuple(-k if (u<3)==(v<3) else q-1 for u in range(6) for v in range(u+1,6))
    terms = distance_terms(k)
    total = Fraction(0)
    for (i, p), (j, r), (l, s) in product(terms, repeat=3):
        a, b, c = i[4], j[4], l[4]  # transverse dot powers on 01, 02, 12
        coefficient = angular(q, a, b, c)
        if coefficient:
            total += (p*r*s*coefficient
                      * moment(q, i[0]+j[0], i[2]+j[2]+(a+b)//2)
                      * moment(q, i[1]+l[0], i[3]+l[2]+(a+c)//2)
                      * moment(q, j[1]+l[1], j[3]+l[3]+(b+c)//2))
    return beta, total


if __name__ == "__main__":
    for q, known in ((3,1),(5,Fraction(23,69984)),(7,Fraction(75409,9331200000000)),(9,None)):
        _, result = auxiliary(q)
        if known is not None and result != known:
            raise ArithmeticError(f"Wrong isolated period at q={q}")
        print(q, result)
