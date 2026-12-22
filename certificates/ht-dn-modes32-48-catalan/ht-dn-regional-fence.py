"""Exact regional fences for the physical j=32..48 pin modes at X0=1/64.

Usage: python ht-dn-j21-regional-fence.py LOW_RESIDUES HIGH_RESIDUES
The input slices are emitted by the frozen native residue scripts.
"""
from fractions import Fraction as F
from math import comb
import json
import sys

if len(sys.argv)!=4:
    raise AssertionError("provide mode, authentic low slice, authentic high slice")
J=int(sys.argv[1])
if not 32<=J<=48:
    raise AssertionError("outside frozen physical block")
DEG=J+1
X0=F(1,64)
Z=F(0)

def read(path):
    with open(path) as handle:
        return list(map(F,json.load(handle)))

def trim(p):
    while len(p)>1 and p[-1]==0:
        p.pop()
    return p

def add(*polys):
    return trim([sum((p[k] if k<len(p) else Z for p in polys), Z)
                 for k in range(max(map(len,polys)))])

def scale(p,c):
    return trim([x*c for x in p])

def mul(p,q):
    out=[Z]*(len(p)+len(q)-1)
    for i,x in enumerate(p):
        for k,y in enumerate(q):
            out[i+k]+=x*y
    return trim(out)

def der(p):
    return [k*p[k] for k in range(1,len(p))] or [Z]

def X(p):
    return [Z]+p

def divide_at_one(p,count):
    for _ in range(count):
        if len(p)<2:
            raise AssertionError("excessive (1-X) valuation")
        q=[]
        for x in p[:-1]:
            q.append(x+(q[-1] if q else Z))
        if p[-1]!=-q[-1]:
            raise AssertionError("nonzero exact (1-X) remainder")
        p=trim(q)
    return p

def pullback(p,left,right):
    step=right-left
    n=len(p)-1
    lp=[left**i for i in range(n+1)]
    sp=[step**i for i in range(n+1)]
    return [sp[k]*sum((p[i]*comb(i,k)*lp[i-k] for i in range(k,n+1)),Z)
            for k in range(n+1)]

def bernstein(p):
    n=len(p)-1
    return [sum((p[i]*F(comb(k,i),comb(n,i)) for i in range(k+1)),Z)
            for k in range(n+1)]

def min_guard(label,p,left,right):
    values=bernstein(pullback(p,left,right))
    bad=[i for i,b in enumerate(values) if b<=0]
    print(label,"subinterval",str(left),str(right),"coefficients",len(values),
          "nonpositive_indices",bad,"minimum",str(min(values)),flush=True)
    return not bad

lo,hi=map(read,sys.argv[2:])
if len(lo)!=J+2 or len(hi)!=2*J+4 or any(hi[:J+2]):
    raise AssertionError("wrong native residue slice")
rho=lo+hi[J+2:]
g=divide_at_one(rho,J+2)
if len(g)!=DEG+1 or not g[-1]:
    raise AssertionError("wrong exact quotient degree")
native_b=bernstein(g)
N=2*DEG+1
same=[sum((rho[i]*comb(N-i,k-i) for i in range(k+1)),Z)/comb(DEG,k)
      for k in range(DEG+1)]
if native_b!=same:
    raise AssertionError("independent low-residue Bernstein transform mismatch")

df=der(rho)
curvpoly=add(mul(rho,df),X(mul(rho,der(df))),scale(X(mul(df,df)),-1))
h=divide_at_one(scale(curvpoly,-1),2*J+2)
A=add(g,X(der(g)))
R=add(A,scale(X(add(A,scale(g,J+2))),-1))

cM=sum((x/F(k+1) for k,x in enumerate(rho)),Z)
beta=F(1)
cA=F(1)
for k in range(1,2*J+1):
    beta*=F(2*k+1,2*k+8)
    cA+=comb(2*J,k)*(-2)**k*beta
deficit=cA-cM
print("native_active_mass",cA,"native_mixed_mass",cM,"native_deficit",deficit,flush=True)
checks=(min_guard("density_quotient",g,F(0),F(1)),
        min_guard("negative_log_curvature",h,X0,F(1)),
        min_guard("positive_radial_derivative",R,F(0),X0))
if not all(checks) or not (deficit>0 and cM>0 and cA>0):
    raise AssertionError("strict regional or true-mass guard failed")
print(f"PASS physical j={J} regional density, curvature, radial derivative and true positive deficit")
