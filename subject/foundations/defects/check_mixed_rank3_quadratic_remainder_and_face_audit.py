"""Exact checks for the cubic remainder's heat factor parity and face mass."""
import sympy as s
import mpmath as mp

A,x,T,n=s.symbols("A x T n",real=True)
D=lambda z: s.exp(-z*z/T)/s.sqrt(T)
F=lambda z: z*s.exp(-z*z/T)/T**s.Rational(3,2)
assert s.simplify(-s.diff(F(n),n)/2-s.diff(D(n),T))==0
for sign,fun,parity in ((-1,D,-1),(1,F,-1),(-1,F,1),(1,D,1)):
    pair=fun(A-x)+sign*fun(A+x)
    assert s.simplify(pair.subs(A,-A)-parity*pair)==0
    if parity<0:
        assert s.simplify(pair.subs(A,0))==0
        assert s.simplify(s.diff(pair,A,2).subs(A,0))==0
    else:
        assert s.simplify(s.diff(pair,A).subs(A,0))==0

a,w=s.symbols("a w", positive=True)
# Integrals of the explicitly split models on [0,1], 0<a<1.
j_der=s.integrate(1,(w,0,a))+s.integrate(a*a/w**2,(w,a,1))
j_und=s.integrate(w,(w,0,a))+s.integrate(a*a/w,(w,a,1))
assert s.simplify(j_der-(2*a-a*a))==0
assert s.simplify(j_und-a*a*(s.Rational(1,2)-s.log(a)))==0
assert s.integrate(s.exp(-w*w),(w,-s.oo,s.oo))==s.sqrt(s.pi)

# Test the finite face rather than directly integrating sign(n) from F.
mp.mp.dps=30
for e in (1,3,7):
    eps=mp.mpf(10)**(-e)
    face=mp.quad(lambda z: mp.exp(-z*z)/(1+eps*z*z),[-mp.inf,0,mp.inf])
    assert abs(face-mp.sqrt(mp.pi))<=eps*mp.sqrt(mp.pi)/2
print("Parity fold and symmetric Taylor cancellations verified exactly.")
print("Exact local-error integral models and heat-face mass passed.")

R=s.Rational
gamma_bound=R(5,1)*6/(R(3,2)*R(11,4)*R(7,4)*R(3,4))*(R(1,2)+R(3,4)*R(1,4)/R(15,4))/R(5,8)
assert gamma_bound<5
q=R(1,10000)
assert 5*s.sqrt(q)+2*q*q<R(51,1000)
print("Exact relative sign budget at spectator momentum 1/10000 passed.")
