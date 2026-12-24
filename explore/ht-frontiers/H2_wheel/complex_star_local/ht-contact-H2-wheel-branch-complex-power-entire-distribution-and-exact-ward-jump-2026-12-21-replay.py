#!/usr/bin/env python3
"""Exact trigonometric/residue algebra for the transverse Ward formula."""
import sympy as S
p=S.symbols('p', real=True)
for m in range(7):
 for n in range(7-m):
  N=m+n+2
  h=m-n-p
  J=2*S.sin(S.pi*h)/h
  assert J.subs(p,N)==0
  assert S.simplify(S.diff(J,p).subs(p,N)-S.pi/(n+1))==0
  q=S.Rational(11,2)
  assert S.simplify(J.subs(p,q)-2*(-1)**(m-n)/(m-n-q))==0
for N in range(1,11):
 j=N-1
 c=S.limit(S.sin(S.pi*p)/(N-p),p,N)/S.factorial(j)
 assert S.simplify(c-S.pi*(-1)**(N+1)/S.factorial(j))==0
assert S.sin(11*S.pi/2)==-1
print('28 full angular cancellation coefficients; ten integer delta residues; physical Ward cut sign -1')
