#!/usr/bin/env python3
"""Exact angular-cut cone identities and projective split realization."""
import sympy as S
x,y,t=S.symbols('x y t', real=True)
a=x+S.I*y
b=(t-a)/(1+a)
c=a*b
D=S.expand((1+a)*S.conjugate(1+a))
q=(1+t)/D
M=t-(1+t)*(x*x+y*y)/D
assert S.cancel(q*a+b-M)==0
assert S.cancel(q*c+(q-1)*b-((x-t)**2+y*y)/D)==0
assert S.cancel(c+(1-q)*a-(1+t)*(x*x+y*y)/D)==0
assert S.expand(S.im(b))+q*y==0 or S.simplify(S.im(b)+q*y)==0
J=S.Matrix([[1,1,0],[1,0,1],[0,1,1]])
assert J.det()==-2
A,B,C=S.symbols('A B C', positive=True)
u,v,w=S.sqrt(A*B/C),S.sqrt(A*C/B),S.sqrt(B*C/A)
assert S.simplify(u*v)==A and S.simplify(u*w)==B and S.simplify(v*w)==C
for a0,t0 in ((1+S.I,-S.Rational(1,4)),(-1+S.I/4,-S.Rational(1,2)),(S.I/8,-S.Rational(1,32))):
 b0=S.cancel((t0-a0)/(1+a0))
 D0=S.expand((1+a0)*S.conjugate(1+a0))
 q0=(1+t0)/D0
 M0=S.cancel(q0*a0+b0);assert M0<0
 pos=(0,q0-1,q0) if q0>=1 else (1-q0,0,1)
 P0=S.cancel(pos[0]*a0+pos[1]*b0+pos[2]*a0*b0);assert P0>0
 A0,B0,C0=P0*q0-M0*pos[0],P0-M0*pos[1],-M0*pos[2]
 assert min(A0,B0,C0)>0
 assert S.cancel(A0*a0+B0*b0+C0*a0*b0)==0
 print("physical angular cut",t0,"positive coefficients on a,b,ab",A0,B0,C0)
print("symbolic cone identities, logarithmic Jacobian, projective realization EXIT0")
