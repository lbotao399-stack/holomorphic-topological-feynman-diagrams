"""Directed dyadic interval Riemann enclosure; no floating-point arithmetic."""
from fractions import Fraction as F
from pathlib import Path
from math import isqrt
import hashlib, json, sys

S=1<<192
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
def atan_bounds(x,n=112):
    x=F(x)
    p=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(n))
    q=p+(-1)**n*x**(2*n+1)/(2*n+1)
    return (min(p,q),max(p,q))
a=atan_bounds(F(1,5)); b=atan_bounds(F(1,239))
PI=rect(16*a[0]-4*b[1],16*a[1]-4*b[0]) # Machin
# Exact endpoint arithmetic; trusted expression strings are hash-pinned below.
from sympy import I as symI, sqrt as symsqrt, sympify
R2=sqrt(rational(2))
Tc=O; Tl=sub(R2,O); Tr=add(R2,O)
def real_const(x): return cen(rational(x))
def eval_expr(x):
    if x.is_Rational:return real_const(F(int(x.p),int(x.q)))
    if x==symI:return (Z,O)
    if x==symsqrt(2):return cen(R2)
    if x.is_Add:
        out=cen(Z)
        for y in x.args:out=cadd(out,eval_expr(y))
        return out
    if x.is_Mul:
        out=cen(O)
        for y in x.args:out=cmul(out,eval_expr(y))
        return out
    if x.is_Pow and x.exp.is_Integer:
        a=eval_expr(x.base); n=int(x.exp)
        return cpow(cinv(a),-n) if n<0 else cpow(a,n)
    raise ValueError(str(x))
def val(text):return eval_expr(sympify(text))
def atan_interval(x):
    # Two exact half-angle reductions put |z| <= tan(pi/8)<1/2.
    for _ in range(2):
        x=mul(x,inv(add(O,sqrt(add(O,square(x))))))
    assert max(abs(x[0]),abs(x[1]))<S//2
    lo=atan_bounds(F(x[0],S))[0]; hi=atan_bounds(F(x[1],S))[1]
    return rect(4*lo,4*hi)
def log_pos(x):
    assert x[0]>0
    z=mul(sub(x,O),inv(add(x,O)))
    assert 5*max(abs(z[0]),abs(z[1]))<3*S
    def br(y):
        y=F(y,S); n=160
        p=2*sum(y**(2*j+1)/(2*j+1) for j in range(n))
        err=2*abs(y)**(2*n+1)/((2*n+1)*(1-y*y))
        return p-err,p+err
    return rect(br(z[0])[0],br(z[1])[1])
def cmod(a): return sqrt(add(square(a[0]),square(a[1])))
def Q(e,t):
    k=mul(rational(3*e),inv(R2))
    return (add(mul(add(rational(-1),k),square(t)),add(O,k)),mul(rational(-2),t))
def sheet_y(e,t):
    z=csqrt(Q(e,t),-1)
    assert z[0][0]>0 and z[1][1]<0
    return z
def Rplus(t):
    kap=mul(add(rational(11),mul(rational(6),R2)),rational(F(1,7)))
    y=sheet_y(1,t)
    A=(Z,sub(O,kap))
    B=(mul(rational(2),t),mul(rational(-2),kap))
    z=cmul(A,y)
    out=cmul(cadd(z,tuple(neg(v) for v in B)),cinv(cadd(z,B)))
    assert out[1][1]<0
    return out
def shifted_argument(R):
    return atan_interval(mul(R[0],inv(neg(R[1]))))
L=(Z,mul(rational(2),sub(shifted_argument(Rplus(Tc)),shifted_argument(Rplus(Tl)))))
assert 0<L[1][0] and L[1][1]<PI[0]
# M=sqrt(-i/2) log(1+i+sqrt(1+2i)); the log argument is in quadrant I.
beta=cadd((O,O),csqrt((O,rational(2)),1))
assert beta[0][0]>0 and beta[1][0]>0
logbeta=(log_pos(cmod(beta)),atan_interval(mul(beta[1],inv(beta[0]))))
M=cmul((rational(F(1,2)),rational(F(-1,2))),logbeta)
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="d7fec33da2972e866eb06c92e35a034573deb7aba7e40c6296da35682f4ca81e"
obj=json.loads(raw)
def endpoint(e,t,coeffs):
    coeff={int(j):val(v) for j,v in coeffs}
    assert max(coeff)<=24
    p=cen(Z)
    for j in range(24,-1,-1):
        p=cadd(cscale(p,t),coeff.get(j,cen(Z)))
    d=cmul(cpow((t,rational(-1)),13),cpow(Q(e,t),6))
    return cmul(cmul(sheet_y(e,t),p),cinv(d))
def csub(a,b): return cadd(a,tuple(neg(v) for v in b))
A={}; R={}
for name in ("rational","master"):
    A[name]=cen(Z)
    rr=[]
    for e,t0,t1 in ((1,Tl,Tc),(-1,Tc,Tr)):
        g=mul(rational(F(-e*8**7,3)),sqrt(rational(32)))
        term=obj[str(e)][name]
        A[name]=cadd(A[name],cscale(csub(endpoint(e,t1,term["X_descending"]),
                                         endpoint(e,t0,term["X_descending"])),g))
        rr.append(cscale(val(term["scaled_residue"]),g))
    def intersect(a,b):
        v=(max(a[0],b[0]),min(a[1],b[1]))
        assert v[0]<=v[1]
        return v
    R[name]=tuple(intersect(a,b) for a,b in zip(*rr))
logpart=cmul(cadd(R["rational"],cmul(R["master"],M)),L)
ans=cscale(cadd(cadd(A["rational"],cmul(A["master"],M)),logpart),PI)
def pack(z):return list(map(list,z))
print(json.dumps({"format":"ht-h2-contact-endpoint-directed-v1",
    "hermite_sha256":hashlib.sha256(raw).hexdigest(),"integer_denominator":S,
    "A_rational":pack(A["rational"]),"A_master":pack(A["master"]),
    "R_rational":pack(R["rational"]),"R_master":pack(R["master"]),
    "L":pack(L),"master":pack(M),"log_contribution_over_pi":pack(logpart),
    "contact":pack(ans)},sort_keys=True))
