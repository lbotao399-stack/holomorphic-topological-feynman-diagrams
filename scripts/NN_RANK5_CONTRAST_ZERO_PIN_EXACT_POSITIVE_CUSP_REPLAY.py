import sympy as s
from sympy import Rational as Q

def B(a,b):
    return s.simplify(s.gamma(a)*s.gamma(b)/s.gamma(a+b))

phi_moment = s.pi/4 - B(Q(7,2),Q(1,2))/2
native_moment = s.simplify(5/(12*s.pi)*B(3,Q(5,2))*phi_moment)
a = B(Q(9,2),Q(3,2))/B(4,Q(3,2))
b = B(Q(9,2),Q(1,2))/(8*B(4,Q(3,2)))
F1 = B(Q(3,2),4)/B(1,4)
I = s.simplify(-4*F1*(a+b))
Jprime = s.simplify(16/s.pi*native_moment*I)
assert phi_moment==3*s.pi/32 and native_moment==Q(1,504)
assert s.simplify(a-2205*s.pi/8192)==0 and s.simplify(b-11025*s.pi/32768)==0
assert F1==Q(128,315) and I==-63*s.pi/64 and Jprime==-Q(1,32)
assert -2*Jprime == Q(1,16)
print("Exact native moment, Gamma integral, canonical derivative, and physical cusp slope passed")
