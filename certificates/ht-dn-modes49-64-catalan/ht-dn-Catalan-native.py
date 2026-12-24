"""Generate exact native rho_j via independent positive and signed Catalan rows."""
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path
import json
import sys

if len(sys.argv)!=3:
    raise AssertionError("provide mode and existing output directory")
j=int(sys.argv[1])
if not 49<=j<=64:
    raise AssertionError("outside frozen native block")
d=j+1
N=2*j+3

def w(p,r):
    if not r:return F(1)
    a=F(p)
    for i in range(1,r):
        a*=p+r+i
    return a/(4**r*factorial(r))

# A_r=[t^r](1-t)^(-d)(1-2t)^(-4), B_r=(A_r-2A_(r-1)).
# The numerator recurrence is obtained by exact logarithmic differentiation.
A=[1]
for r in range(d):
    val=(3*r+d+8)*A[r]-(2*r+2*d+6)*(A[r-1] if r else 0)
    k,rem=divmod(val,r+1)
    if rem:raise AssertionError("nonintegral positive row recurrence")
    A.append(k)

def a(r):return A[r] if r>=0 else 0
def b(r):return a(r)-2*a(r-1)
gam=[]
for k in range(d+1):
    r=d-k
    value=k*(a(r)+b(r))+a(r-1)+2*b(r-1)
    gam.append(F(value,2*(4**j)*factorial(k)))
if min(gam)<=0:raise AssertionError("strict positive native Bernstein row failed")

# Independent signed rising-Newton route from ordinary Lagrange coefficients.
poch=[F(1)]
for m in range(1,j+1):
    poch.append(poch[-1]*F(2*m+3,2*m))
def numer_at(p):
    return sum(w(p,r)*((F(p)+F(1,2))*poch[j-r]+(j-r+1)) for r in range(j+1))
samples=[numer_at(-v) for v in range(d+1)]
for k,gamma in enumerate(gam):
    via_diff=sum(((-1)**v)*comb(k,v)*samples[v] for v in range(k+1))/factorial(k)
    if gamma!=via_diff:raise AssertionError("independent Catalan finite difference mismatch")
print("PASS native positive Catalan row and all independent signed differences",flush=True)

scale=F(48,5)*factorial(2*j)
raw=[F(0)]*(N+1)
for k,gamma in enumerate(gam):
    c=scale*gamma/factorial(N-k)
    for h in range(N-k+1):
        raw[k+h]+=c*comb(N-k,h)*(-1)**h
cM=sum((v/F(i+1) for i,v in enumerate(raw)),F(0))
for n in (0,1,3,j):
    direct=sum((v/F(n+i+1) for i,v in enumerate(raw)),F(0))
    mixed=scale*numer_at(n+1)*F(factorial(n),factorial(n+2*j+4))
    if direct!=mixed:raise AssertionError("independent Mellin substitution mismatch n="+str(n))
print("PASS exact density and independent Mellin substitutions n=0,1,3,j; cM =",cM,flush=True)
if not Path(sys.argv[2]).is_dir():
    raise AssertionError("provide existing output directory")
dest=Path(sys.argv[2])
for part,values in (("low",raw[:d+1]),("high",[F(0)]*(d+1)+raw[d+1:])):
    with (dest/f"j{j}-{part}.json").open("x",encoding="utf-8") as f:
        json.dump([f"{v.numerator}/{v.denominator}" for v in values],f,separators=(",",":"))
        f.write("\n")
