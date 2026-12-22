"""Exact truncated Laurent residues at t=i, on the conic sheet y(i)=2."""
import hashlib,json,sys
from pathlib import Path
from functools import lru_cache
from sympy import I,sqrt
from sympy.polys.domains import QQ

raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="88fa23e3a7b1ed79c2473fe654c2c3f868749552e98a4922ae66eb69260b3136"
obj=json.loads(raw)
assert obj["format"]=="ht-h2-vertical-contact-anchor-coefficients-v1"
K=QQ.algebraic_field(I,sqrt(2))
ii=K.from_sympy(I); rt2=K.from_sympy(sqrt(2))
zero,one=K.zero,K.one
N=15
def C(x): return (K.convert(x),)+(zero,)*(N-1)
def scalar(a,c): return tuple(c*x for x in a)
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def mul(a,b):
    return tuple(sum((a[j]*b[i-j] for j in range(i+1)),zero) for i in range(N))
def inv(a):
    assert a[0]!=zero
    v=[one/a[0]]
    for j in range(1,N):
        v.append(-sum((a[k]*v[j-k] for k in range(1,j+1)),zero)/a[0])
    return tuple(v)
def power(a,n):
    if n<0:return power(inv(a),-n)
    v=C(one)
    for _ in range(n):v=mul(v,a)
    return v
def root(a,v0):
    assert v0*v0==a[0]
    v=[v0]
    for j in range(1,N):
        v.append((a[j]-sum((v[k]*v[j-k] for k in range(1,j)),zero))/(2*v0))
    return tuple(v)

t=(ii,one)+(zero,)*(N-2)
ti=inv(t)
s=scalar(add(t,scalar(ti,-one)),one/2)
ds=scalar(add(C(one),power(ti,2)),one/2)
assert s[0]==ii and ds[0]==zero
out={}
for e in (1,-1):
    a=-one+(3*e*one)/rt2; b=one+(3*e*one)/rt2
    Q=add(add(scalar(power(t,2),a),scalar(t,-2*ii)),C(b))
    W=scalar(mul(Q,ti),one/4)
    y=root(Q,2*one)
    assert Q[0]==4*one and W[0]==-ii
    pref=mul(mul(power(t,8),inv(y)),ds)
    @lru_cache(None)
    def jet(n,k):
        return mul(mul(pref,power(s,n)),power(W,k-6))[14]/(K.convert(k)-13*one/2)
    chan={}
    for name in ("rational","master"):
        total=zero
        for n,k,re,rd,im,idn in obj["channels"][name]["F"]:
            assert n+k<=12
            f=K.convert(re)/rd+ii*K.convert(im)/idn
            total+=f*jet(n,k)
        chan[name]={"scaled_residue":str(K.to_sympy(total)),"zero":total==zero}
    out[str(e)]=chan
# Restore the common factor -e*pi*8^7*sqrt(32)/(2*C), C=3/2,
# for the full sheet residue in this chosen conic coordinate chart.
print(json.dumps(out,sort_keys=True))
