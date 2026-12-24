#!/usr/bin/env python3
"""Check both resultants using the independent Newton coordinates and direct field resultants."""
import json
import math
import sympy as s
ind=json.load(open('independent.log'))
primary=json.load(open('solve.json'))
recip=json.load(open('reciprocal.json'))
p=ind['p']
assert ind['diffs']==primary['diffs'] and ind['resPoly']==primary['resPoly']
assert len(primary['resPoly'])==len(recip['reciprocalResultant'])==50
assert primary['resPoly'][-1]==59305 and recip['reciprocalResultant'][-1]==940698
z=s.symbols('z')
G=s.GF(p)
basis=[(i,j) for i in range(8) for j in range(8-i)]
functionbasis=[s.Poly(math.prod(z-k for k in range(j))*pow(math.factorial(j),-1,p),z,domain=G) for j in range(8)]
def local(r):
    ans=[]
    for v in ind['diffs']:
        w=s.Poly(0,z,domain=G)
        for h,(i,j) in zip(v,basis):
            w+=functionbasis[j]*(h*math.prod(r-1-k for k in range(i))*pow(math.factorial(i),-1,p)%p)
        ans.append(w)
    return ans
for r in list(range(50))+[50,51,64,9680,p-1]:
    A,B=local(r)
    assert A.degree()==B.degree()==7 
    assert [int(A.LC())%p,int(B.LC())%p]==[735109,620310]
    direct=int(A.resultant(B))%p
    expected=sum(v*pow(r,j,p) for j,v in enumerate(recip['reciprocalResultant']))%p
    assert direct==expected,(r,direct,expected)
for q in (primary['resPoly'],recip['reciprocalResultant']):
    P=s.Poly.from_list(list(reversed(q)),z,domain=G)
    assert P.gcd(P.diff()).degree()==0
    h=s.Poly(z,z,domain=G); H=s.Poly(1,z,domain=G); n=p
    while n:
        if n&1:H=(H*h).rem(P)
        h=(h*h).rem(P);n//=2
    assert P.gcd(H-s.Poly(z,z,domain=G)).degree()==0
print('Both projections squarefree and rootless in F',p,'reciprocal values independently matched at 55 count residues.')
