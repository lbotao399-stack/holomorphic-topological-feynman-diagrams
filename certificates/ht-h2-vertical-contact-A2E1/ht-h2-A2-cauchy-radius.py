"""Cheap exact majorant certificate for a tiny A2 vertical-contact sign square."""
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path
from math import comb
import hashlib,json,sys

raw=Path(sys.argv[1]).read_bytes()
anchor_raw=Path(sys.argv[2]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75"
assert hashlib.sha256(anchor_raw).hexdigest()=="ed2019eb1d069712e50fdec5c8e3c25fa119ebb8ff6336b9f60eafb103b0f188"
rows=[tuple(map(int,line.split())) for line in raw.decode("ascii").splitlines()[1:]]
assert len(rows)==15842
assert min(i+k+p+q for i,j,k,l,m,n,p,q,r,s,c in rows)==6
@lru_cache(None)
def ipow(j):
    if j==1:return (),F(1)
    if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
    r=j-1
    a,b=ipow(j-1)
    g=F(2*j-3,2*j-2)
    return ((F(1,2*r),r,-r),*((g*x,i,m) for x,i,m in a)),g*b
@lru_cache(None)
def ch_bound(k,l):
    # |T|, |T|^-1 <=2; |1+b|, |1+b|^-1 <=4;
    # |1+a|, |1+a|^-1 <=4, on the complete complex polydisc.
    al=F(3,2)+k
    be=1/al
    for h in range(1,6-k):be*=h/(al+h)
    M,N=k+1,l+1
    a=b=F(0)
    for h in range(7-N):
        z=2*be*comb(6-N,h)
        for j in range(N+h+1):
            terms,g=ipow(7-M-j)
            c=z*comb(N+h,j)
            q=k+l+h
            for v,i,m in terms:
                a+=abs(c*v)*(2**abs(q+i))*(4**abs(l-k+5+m))*(4**abs(5+m))
            b+=abs(c*g)*(2**abs(q))*(4**abs(l-k+5))*(4**5)
    return max(a,b)
B=F(0)
count=0
for i,j,k,l,m,n,p,q,r,s,c in rows:
    if i+k+p+q>8:continue
    assert min(i,j,k,l,m,n,p,q,r,s)>=0
    count+=1
    B+=abs(c)*ch_bound(r,s)*256**(i+j+k+l+m+n+p+q)
assert B>0 and count==1985
Bceil=(B.numerator+B.denominator-1)//B.denominator
b=Bceil.bit_length()
assert B<2**b
radius_exponent=b+130
assert radius_exponent>13
# Sup norm <= 2^88 B. Inner-polydisc Cauchy radius 2^-13 yields
# each component's partial <= 2^101 B and sum <=2^(102+b).
error=F(1,2**(radius_exponent-(102+b)))
obj=json.loads(anchor_raw)
D=obj["integer_denominator"]
m=min(F(obj["contact"][0][0],D),-F(obj["contact"][1][1],D))
assert m>error>0
print(json.dumps({"format":"ht-h2-A2-cauchy-radius-v1",
    "signed_rows_sha256":hashlib.sha256(raw).hexdigest(),
    "anchor_sha256":hashlib.sha256(anchor_raw).hexdigest(),
    "retained_rows":count,"coefficient_majorant_ceiling":Bceil,
    "coefficient_majorant_bits":b,"radius_exponent":radius_exponent,
    "gradient_sum_bound_exponent":102+b,
    "perturbation_bound":[error.numerator,error.denominator],
    "anchor_margin":[m.numerator,m.denominator]},sort_keys=True))
