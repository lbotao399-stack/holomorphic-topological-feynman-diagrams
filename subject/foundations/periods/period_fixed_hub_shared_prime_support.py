#!/usr/bin/env python3
"""Exact fixed-prime-support Lie-cut determinant certificates."""
from fractions import Fraction
from collections import Counter
from math import gcd
from functools import reduce

# Ordered application words of the unscaled C=-2G symbol.
C_SYMBOL = {
    "UUUVV": -32, "UUVUV": -16, "UUVVU": -16, "UUVVV": 64,
    "UVUUV": 16, "UVUVU": 16, "UVVUU": 32, "UVVUV": -32, "UVVVU": -32,
}
def bracket(a, b):
    z = Counter()
    for w, c in a.items():
        for v, d in b.items():
            z[w+v] += c*d
            z[v+w] -= c*d
    return dict((w,c) for w,c in z.items() if c)
def right_nested(w):
    return reduce(lambda b, a: bracket({a:1}, b), reversed(w[:-1]), {w[-1]:1})
def val(n, p):
    assert n > 0
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k
def prime_support(n):
    s, k = set(), 2
    while k*k <= n:
        while n % k == 0:
            n //= k
            s.add(k)
        k += 1
    if n > 1:
        s.add(n)
    return s
def column(mark, pset, op):
    a,b = mark
    assert 0 < 2*a < b and gcd(a,b) == 1
    assert prime_support(a*b*(b-a)) == set(pset)
    values = [
        {"U": val(b-a,p)-val(a,p), "V": val(b,p)-val(a,p)}
        for p in pset
    ]
    z=0
    for w,c in op.items():
        for s,d in C_SYMBOL.items():
            t=c*d
            for letter, coordinate in zip(s,w):
                t *= values[int(coordinate)][letter]
            z+=t
    return -Fraction(z,2)
def det(data):
    A = [[Fraction(x) for x in row] for row in data]
    z = Fraction(1)
    for k in range(len(A)):
        i = next((i for i in range(k,len(A)) if A[i][k]),None)
        if i is None: return 0
        if i != k:
            A[i],A[k] = A[k],A[i]
            z = -z
        p = A[k][k]
        z *= p
        for i in range(k+1,len(A)):
            q = A[i][k]/p
            for j in range(k+1,len(A)):
                A[i][j] -= q*A[k][j]
            A[i][k] = 0
    return z
A, B = {"0": 1}, {"1": 1}
def L(a,b):
    return bracket(a,bracket(a,bracket(bracket(a,b),b)))
def M(a,b):
    return bracket(bracket(a,b),bracket(a,bracket(a,b)))
pair_marks=[(1,3),(1,4),(1,9)]
D=[[column(m,(2,3),op) for m in pair_marks] for op in [L(A,B),M(A,B),L(B,A)]]
assert D == [[-24,-256,-2592],[-8,128,-864],[-32,-96,-2304]]
assert det(D)==-5898240
marks=[(2,5),(1,6),(3,8),(4,9),(1,10),(1,16),(1,25),(9,25),(2,27),(5,32),(1,81),(3,128)]
words=["00101","00202","00112","00102","00212","01101","01102","01112","01202","01212","02202","02212"]
D=[[column(m,(2,3,5),right_nested(w)) for m in marks] for w in words]
assert det(D)==-23130169768423411734398643008962560
print("exact shared-support determinants", -5898240, det(D))
