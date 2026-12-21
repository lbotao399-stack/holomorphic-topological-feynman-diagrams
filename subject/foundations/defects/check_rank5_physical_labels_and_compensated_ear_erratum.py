from itertools import product
from fractions import Fraction as F
from math import prod
import sympy as S
E=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3),(0,4),(4,1),(6,5),(5,0),(6,0))
TREE=(0,1,2,6,8,9); CHORD=(3,4,5,7,10)
OUT=[sum(a==v for a,b in E) for v in range(6)]
def parity(z):return all(prod(z[i] for i,e in enumerate(E) if v in e)==(-1)**(1+OUT[v]) for v in range(6))
def labels(a,b,g,e,z):return (-a*b*e,a*g,-b*g,a,b,g,e,e,-z,-z,z)
all_labels={chi for chi in product((1,-1),repeat=11) if parity(chi)}
assert all_labels=={labels(*q) for q in product((1,-1),repeat=5)}
assert len(all_labels)==32
def switch(sig,eta):
    return tuple(sig[i]*eta[a]*eta[b] for i,(a,b) in enumerate(E))
def weight(chi,sig):return prod(c for c,z in zip(chi,sig) if z<0)
def real_orientation(eta):
    return prod(eta[a] for a,b in E)*prod(eta[:6])
eta=(1,-1,1,1,1,1,1)
assert real_orientation(eta)==-1
for k in (-1,1):
 for e in (-1,1):
    chi=labels(k,k,1,e,-1)
    assert parity(chi)
    # Native core reflection at 01; outer chord is reflected for the sole nonzero exterior gauge.
    for n in (+1,-1):
      native=(-1,1,1,1,1,1,1,n,1,1,-1)
      gauged=switch(native,eta)
      assert gauged==(1,1,1,-1,-1,1,1,-n,1,1,-1)
      # Remove the common exterior reflected-chord factor.
      wn=weight(chi,native)/chi[10]; wg=weight(chi,gauged)/chi[10]
      assert wg==(e if n==1 else 1) and wn==-wg
      assert weight(chi,native)*real_orientation(eta)==weight(chi,gauged)
# Passive swap 2<->3: only the edge 23 is reversed.
pm=(0,1,3,2,4,5,6)
for u,v,w in product((-1,1),repeat=3):
    sig=(1,1,1,u,v,w,1,1,1,1,1)
    mapped=[0]*len(E); orient=1
    for i,(a,b) in enumerate(E):
        aa,bb=pm[a],pm[b]
        if (aa,bb) in E:j=E.index((aa,bb))
        else:j=E.index((bb,aa));orient*=sig[i]
        mapped[j]=sig[i]
    assert tuple(mapped[3:6])==(v,u,w) and orient==w
assert labels(-1,-1,1,1,-1)==(-1,-1,1,-1,-1,1,1,1,1,1,-1)
assert labels(-1,-1,-1,1,-1)==(-1,1,-1,-1,-1,-1,1,1,1,1,-1)
# Independently form updated Gaussian covariance directly in TREE coordinates (d,s).
a,C,c=S.symbols('a C c',positive=True)
row=S.Matrix([S.Rational(-1,2),S.Rational(1,2)]) # X0=(s-d)/2
for tree_direct,q,prec,mass,den in (
 (True,S.Matrix([1,0]),S.diag(a+c,C),S.sqrt(a/(a+c)),a+c),
 (False,S.Matrix([0,-1]),S.diag(a,C+c),S.sqrt(C/(C+c)),C+c)):
    U=prec.inv()/2
    moment=S.sqrt(2/S.pi)*(row.T*U*q)[0]/S.sqrt((row.T*U*row)[0])*mass
    expected=-S.sqrt(a*C)/(S.sqrt(S.pi)*den*S.sqrt(a+C+c))
    assert S.simplify(moment/expected)==1
def B(x,y):return S.gamma(x)*S.gamma(y)/S.gamma(x+y)
rd=S.simplify(3/S.pi*B(S.Rational(3,2),3)*B(S.Rational(1,2),S.Rational(7,2)))
rr=S.simplify(3/S.pi*B(S.Rational(3,2),S.Rational(1,2))*S.Rational(2,7))
assert (rd,rr)==(S.Rational(1,7),S.Rational(3,7)) # native direct, native reflected
assert (rr-rd)/(rd+rr)==S.Rational(1,2) # tree puts minus on native direct
assert F(25,3024)-F(25,6048)==F(25,6048)
print('32 labels, four physical/native gauge pairings, passive-swap signs, and switched conditional Wick beta moments passed')
