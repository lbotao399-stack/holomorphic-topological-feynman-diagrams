#!/usr/bin/env python3
"""Exact identity and cases for simultaneous real-star zeros."""
import sympy as S
w,y,z,P=S.symbols('w y z P', positive=True)
Y=w*z+(1-w)*y
A=P*(w/y+(1-w)/z)
B=P*(w/(1-y)+(1-w)/(1-z))
assert S.cancel(A*B/(P*(A+B)) - Y*(1-Y)/(Y*(1-Y)-w*(1-w)*(y-z)**2))==0
a=b=-S.Rational(3,2)
z0=a*b/(-a-b)
x0=y0=S.Integer(1)
U=lambda x,y,z:a*b*x*y+a*x*z+b*y*z
assert a+b+a*b==-S.Rational(3,4)
assert 0<z0<1 and U(x0,y0,z0)==U(1-x0,1-y0,1-z0)==0
x0=S.Rational(1,2);y0=S.Rational(1,3);z0=S.Rational(2,3)
A0=(A/P).subs({w:S.Rational(1,2),y:y0,z:z0})
B0=(B/P).subs({w:S.Rational(1,2),y:y0,z:z0})
gam=A0*B0/(A0+B0)
assert gam==S.Rational(9,8)>1
assert gam/x0==A0 and gam/(1-x0)==B0
print('real common-zero conic identity, off-diagonal gamma/P=9/8, and cut boundary counterexample passed')
