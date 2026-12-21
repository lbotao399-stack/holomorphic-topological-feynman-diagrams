#!/usr/bin/env python3
"""Independent reciprocal resultant plus compact rootlessness certificates."""
import json,sys,math
from sympy import Poly,GF,symbols,factor_list
D=json.load(open(sys.argv[1])) if len(sys.argv)>1 else DATA
a,c=D['a'],D['c'];p=a['P'];B=a['basis'];W=a['diffs']
R,U=symbols('r u');F=GF(p)
def val(f,x):
    y=0
    for z in f[::-1]: y=(y*x+z)%p
    return y
def bin_(x,i):
    return math.prod(x-k for k in range(i))*pow(math.factorial(i),-1,p)%p
N=[Poly(math.prod((U-k) for k in range(j))*pow(math.factorial(j),-1,p),U,domain=F) for j in range(8)]
def spec(v,r):
    return sum((N[j]*int(t*bin_(r-1,i)%p) for t,(i,j) in zip(v,B)),Poly(0,U,domain=F))
def coeff(q):
    return [int(t)%p for t in q.all_coeffs()[::-1]]
for r in [0,1,7,8,13,16,31,49,50,51,1000,p-1]:
    P,Q=[spec(v,r) for v in W]
    assert P.degree()==7 and Q.degree()==7
    assert [int(P.LC())%p,int(Q.LC())%p]==c["leadXi7"]
    assert int(P.resultant(Q))%p==val(c["reciprocalResultant"],r)
# 50 exact distinct samples determine the actual polynomial of degree at most 49.
assert all(int(spec(W[0],r).resultant(spec(W[1],r)))%p==val(c["reciprocalResultant"],r) for r in range(50))
def powrem(a,n,M):
    z=Poly(1,a.gen,domain=F)
    while n:
        if n&1: z=(z*a).rem(M)
        a=(a*a).rem(M);n//=2
    return z
def witness(L,V):
    X=Poly(V,V,domain=F)
    M=Poly.from_list(L[::-1],gens=V,domain=F)
    assert M.degree()==49 and M.gcd(M.diff()).degree()==0
    rem=powrem(X,p,M)-X; rem=rem.rem(M)
    A,B,G=M.gcdex(rem)
    assert G==Poly(1,V,domain=F) and A*M+B*rem==G
    _,ff=factor_list(M)
    return dict(degree=49,lead=L[-1],factorDegrees=sorted(t.degree() for t,d in ff for _ in range(d)),remainderXpMinusX=coeff(rem),bezoutResultant=coeff(A),bezoutRemainder=coeff(B),gcd=[1],squarefree=True)
src=witness(a['resPoly'],U)
rpt=witness(c['reciprocalResultant'],R)
print(json.dumps(dict(p=p,source=src,count=rpt)))