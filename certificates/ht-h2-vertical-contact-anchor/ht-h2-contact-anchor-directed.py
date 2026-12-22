"""Directed dyadic interval Riemann enclosure; no floating-point arithmetic."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import hashlib, json, sys

S=1<<80
def ceil(n,d): return -((-n)//d)
def rational(q):
    q=F(q)
    return (q.numerator*S//q.denominator,ceil(q.numerator*S,q.denominator))
Z=rational(0)
O=rational(1)
def neg(a): return (-a[1],-a[0])
def add(a,b): return (a[0]+b[0],a[1]+b[1])
def sub(a,b): return add(a,neg(b))
def mul(a,b):
    v=[x*y for x in a for y in b]
    return (min(v)//S,ceil(max(v),S))
def square(a):
    v=[x*x for x in a]
    return ((0 if a[0]<=0<=a[1] else min(v))//S,ceil(max(v),S))
def inv(a):
    assert a[0]*a[1]>0,a
    return (S*S//a[1],ceil(S*S,a[0]))
def sqrt(a):
    assert a[0]>=0,a
    x=isqrt(a[0]*S)
    y=isqrt(a[1]*S)
    return (x,y+(y*y<a[1]*S))
def rect(q0,q1):
    return (rational(q0)[0],rational(q1)[1])
def cen(x): return (x,Z)
def cadd(a,b):return tuple(add(x,y) for x,y in zip(a,b))
def cmul(a,b):
    return (sub(mul(a[0],b[0]),mul(a[1],b[1])),
            add(mul(a[0],b[1]),mul(a[1],b[0])))
def cscale(a,b):return (mul(a[0],b),mul(a[1],b))
def cinv(a):
    t=inv(add(square(a[0]),square(a[1])))
    return (mul(a[0],t),mul(neg(a[1]),t))
def csqrt(a,imag_sign):
    # Principal root on either fixed imaginary sign; origin is excluded.
    R=sqrt(add(square(a[0]),square(a[1])))
    half=rational(F(1,2))
    A=mul(add(R,a[0]),half)
    B=mul(sub(R,a[0]),half)
    # Both radicands are mathematically nonnegative; box dependency may undercut zero.
    A=(max(0,A[0]),A[1]); B=(max(0,B[0]),B[1])
    assert imag_sign*a[1][0]>=0 if imag_sign>0 else a[1][1]<=0
    return (sqrt(A),sqrt(B) if imag_sign>0 else neg(sqrt(B)))
def cpow(a,n):
    v=cen(O)
    for _ in range(n):v=cmul(v,a)
    return v
def atan_bounds(x,n=64):
    x=F(x)
    p=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    q=p+(-1)**n*x**(2*n+1)/(2*n+1)
    return (min(p,q),max(p,q))
a=atan_bounds(F(1,5)); b=atan_bounds(F(1,239))
PI=rect(16*a[0]-4*b[1],16*a[1]-4*b[0]) # Machin
def interval_integral(f,a,b,n):
    # Each f(box) encloses the full cell pointwise; no smoothness assumption or estimated remainder.
    dx=(b-a)/n; acc=cen(Z)
    for j in range(n):
        x=a+j*dx
        acc=cadd(acc,f(rect(x,x+dx)))
    return cscale(acc,rational(dx))
def master(u):
    return cinv(csqrt((O,mul(rational(2),square(u))),1))
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='88fa23e3a7b1ed79c2473fe654c2c3f868749552e98a4922ae66eb69260b3136'
obj=json.loads(raw)
assert obj['format']=='ht-h2-vertical-contact-anchor-coefficients-v1'
assert obj['signed_rows_sha256']=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
polys={}
for name in ('rational','master'):
    P={}
    for n,k,re,rd,im,idn in obj['channels'][name]['F']:
        assert n+k<=12 and 0<=k<=5 and rd>0 and idn>0
        assert (n,k) not in P
        P[n,k]=(rational(F(re,rd)),rational(F(im,idn)))
    polys[name]=P
def integrand(q,sign,P):
    s=sub(mul(rational(2),q),O)
    a=mul(s,rational(F(1,2)))
    # b^2=q^2+(1-q)^2=(1+s^2)/2, bounded away from 0.
    B=sqrt(mul(add(O,square(s)),rational(F(1,2))))
    U=(mul(s,rational(F(1,4))),rational(F(-1,4)))
    W=(add(neg(a),mul(rational(F(3*sign,2)),B)),rational(F(-1,2)))
    assert (W[0][0]>0 if sign>0 else W[0][1]<0)
    # U and the residue value W lie below the real axis at this anchor.
    # Their principal roots implement the transported branch arg in (-3pi/2,pi/2).
    Up=cinv(cmul(cpow(U,7),csqrt(U,-1)))
    Wp=cinv(cmul(cpow(W,6),csqrt(W,-1)))
    sm=cen(Z)
    s_p=[O]
    for _ in range(12): s_p.append(mul(s_p[-1],s))
    w_p=[cen(O)]
    for _ in range(5): w_p.append(cmul(w_p[-1],W))
    for (n,k),c in P.items():
        coefficient=rational(F(1,1)/(F(k)-F(13,2)))
        sm=cadd(sm,cscale(cmul(c,w_p[k]),mul(coefficient,s_p[n])))
    return cscale(cmul(cmul(Up,Wp),sm),mul(rational(F(-2*sign,3)),PI))
def encode(z): return [[int(x),int(y)] for x,y in z]
n=int(sys.argv[2]) if len(sys.argv)>2 else 1024
assert 16<=n<=65536
P={}
for name in ('rational','master'):
    p=polys[name]
    P[name]=cadd(interval_integral(lambda q:integrand(q,1,p),F(0),F(1,2),n),
                 interval_integral(lambda q:integrand(q,-1,p),F(1,2),F(1),n))
M=interval_integral(master,F(0),F(1),2*n)
ans=cadd(P['rational'],cmul(M,P['master']))
print(json.dumps({
    'format':'ht-h2-vertical-contact-anchor-directed-v1',
    'packet_sha256':hashlib.sha256(raw).hexdigest(),
    'cells_per_half':n,'master_cells':2*n,'integer_denominator':S,
    'rational':encode(P['rational']),'master_coefficient':encode(P['master']),
    'euler_master':encode(M),'contact':encode(ans),
    'nonzero_certified':any(lo>0 or hi<0 for lo,hi in ans),
},sort_keys=True))
