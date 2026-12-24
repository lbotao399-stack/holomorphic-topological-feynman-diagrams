import sympy as S
from fractions import Fraction as Q
for k in range(1,10):
    m,n=2*k+1,k+1
    h=m-n
    assert m+h==m+n-1
    for d in range(1,k+1):
        assert (m+d+n+d-1)-(m+d+h)==d
E=[(0,1),(1,2),(1,3),(2,4),(2,5)]
parent={v:u for u,v in E}
def ancestors(x):
    a=[]
    while x in parent:
        a.append(x)
        x=parent[x]
    return a
assert len(ancestors(4))==3
assert [sum(v in ancestors(p) for p,q in E) for u,v in E]==[4,2,0,0,0]
assert all(sum(u==v for u,w in E)%2==0 for v in range(1,6))
assert Q(1,2)**3*(1-Q(1,2))==Q(1,16)
x,t=S.symbols('x t',positive=True)
f=(x*x+3*x+3)*S.exp(-x)/16
assert 2*S.integrate(f,(x,0,S.oo))==1
# Laplace log-density triple convolution via bilateral mgf
assert S.simplify(S.integrate(f*S.exp(S.Rational(1,2)*x),(x,0,S.oo))+
 S.integrate(f*S.exp(-S.Rational(1,2)*x),(x,0,S.oo))-(1-S.Rational(1,4))**-3)==0
print("Subdivision defect, exact depth/character parity, and convolution normalization verified.")
