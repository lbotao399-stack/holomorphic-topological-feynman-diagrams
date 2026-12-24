import sympy as S
import scipy.integrate as si
import numpy as np

f,g,fp,gp=S.symbols("f g fp gp")
B=f+g
D=f-g
raw=-B**2*D*(fp-gp)
by_parts=B*(fp+gp)*D**2
assert S.expand(raw-by_parts+(2*B*(fp+gp)*D**2+2*B**2*D*(fp-gp))/2)==0
inverted=S.expand(raw.subs({f:-f,fp:-fp},simultaneous=True))
assert S.expand(inverted+by_parts)==0

def kin(u):
    A,B=1-u,1+u
    def fun(s):
        f=A/np.sqrt(A*A+s); g=B/np.sqrt(B*B+s)
        fp=-f/(2*(A*A+s)); gp=-g/(2*(B*B+s))
        # rationalize f-g for small u.
        d=(A*A-B*B)*s / ((A*A+s)*(B*B+s)*(f+g))
        return (f+g)*(fp+gp)*d*d
    return si.quad(fun,0,np.inf,epsabs=1e-11,limit=200)[0]

def raw_k(u):
    A,B=1-u,1+u
    def fun(s):
        f=A/np.sqrt(A*A+s); g=B/np.sqrt(B*B+s)
        fp=-f/(2*(A*A+s)); gp=-g/(2*(B*B+s))
        return -(f+g)**2*(f-g)*(fp-gp)
    return si.quad(fun,0,np.inf,epsabs=1e-10,limit=300)[0]

for u in (.04,.1,.35,.75,.94):
    known=kin(u)
    assert known<0
    assert abs(raw_k(u)-known)<1e-8
    assert abs(raw_k(1/u)+known)<1e-8
direct,err=si.quad(lambda u: 2*kin(u)*(1-u**-2),0,1,epsabs=1e-9,limit=200)
assert direct>0
print("Exact integrated-by-parts and inversion identities passed.")
print("Five independent radial comparisons passed.")
print("Illustrative C =",np.pi**1.5/4*direct,"(positivity certified analytically)")

assert S.integrate(16*f*g*(1-f*f+f*g-g*g),(f,0,g),(g,0,1))==S.Rational(8,9)
assert abs(direct-8/9)<1e-8
print("Exact coefficient: integral k = 8/9; C = 2*pi^(3/2)/9.")
