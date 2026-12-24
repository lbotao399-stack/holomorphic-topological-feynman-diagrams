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
# A=2, E=1 reduced elliptic contact checker.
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
def csub(a,b):return cadd(a,tuple(neg(v) for v in b))
def intersect(a,b):
    z=(max(a[0],b[0]),min(a[1],b[1]))
    assert z[0]<=z[1]
    return z
def cinter(a,b):return tuple(intersect(x,y) for x,y in zip(a,b))
def poly_load(v):
    c={int(j):val(x) for j,x in v}
    assert len(c)==len(v)
    return c
def horner(c,t,m):
    assert max(c,default=0)<=m
    out=cen(Z)
    for j in range(m,-1,-1):
        out=cadd(cscale(out,t),c.get(j,cen(Z)))
    return out
def integrate_unit(fun,n):
    acc=cen(Z)
    for j in range(n):
        acc=cadd(acc,fun(rect(F(j,n),F(j+1,n))))
    return cscale(acc,rational(F(1,n)))
b0=(rational(F(-6,5)),rational(F(-3,5)))
a=(Z,rational(2))
gamma=cscale(b0,rational(F(1,12)))
gamma_half=cscale(gamma,rational(F(1,2)))
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=="176e80e0d30c1151ffd9160f35d85954dd8efd2b2e9792fc435f49a952364619"
obj=json.loads(raw)
assert obj["format"]=="ht-h2-A2-E1-derham-v1"
assert obj["signed_rows_sha256"]=="9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75"
P=poly_load(obj["P"])
N=256
side={}
ep={}
basis={}
for e,t0,t1 in ((1,Tl,Tc),(-1,Tc,Tr)):
    dat=obj["sides"][str(e)]
    Q=poly_load(dat["Q"])
    alpha=val(dat["alpha"])
    dt=sub(t1,t0)
    assert dt[0]>0
    def roots(t):
        s=mul(sub(t,inv(t)),rational(F(1,2)))
        q=mul(add(O,s),rational(F(1,2)))
        p=horner(P,t,2); v=horner(Q,t,2)
        U0=cscale(cmul(gamma,p),inv(t))
        U_direct=cscale(cmul(b0,cadd(cen(sub(O,q)),cscale(a,q))),rational(F(1,3)))
        sqrtB=sqrt(mul(add(O,square(s)),rational(F(1,2))))
        V_direct=(add(mul(rational(F(-4,5)),s),mul(rational(3*e),sqrtB)),
                  add(rational(-1),mul(rational(F(3,5)),s)))
        V0=cscale(v,mul(rational(F(1,2)),inv(t)))
        U=cinter(U0,U_direct); V=cinter(V0,V_direct)
        assert U[1][1]<0 and V[1][1]<0
        assert V[0][0]>0 if e>0 else V[0][1]<0
        y=cscale(cmul(csqrt(U,-1),csqrt(V,-1)),t)
        # Cross-check that the product of the lifted roots squares onto the pinned curve.
        cinter(cmul(y,y),cmul(gamma_half,cmul(p,v)))
        return y,p,v
    def primitive(t,X):
        y,p,v=roots(t)
        den=cmul(gamma_half,cmul(cpow(p,7),cpow(v,6)))
        return cmul(cmul(y,horner(X,t,25)),cinv(den))
    # D Taylor jets: D=P*Q, and g=1/y satisfies 2B g'+B'g=0
    # with B=(gamma/2)D. The common factor cancels from that recurrence.
    D={}
    for jp,cp in P.items():
        for jq,cq in Q.items():
            D[jp+jq]=cadd(D.get(jp+jq,cen(Z)),cmul(cp,cq))
    from math import comb
    Dj=[{k-j:cscale(c,rational(comb(k,j))) for k,c in D.items() if k>=j} for j in range(5)]
    def fjet(z,n):
        t=add(t0,mul(dt,z))
        y,p,v=roots(t)
        b=[horner(Dj[j],t,4-j) for j in range(n+1)]
        b[0]=cinter(b[0],cmul(p,v))
        g=[cinv(y)]
        for k in range(1,n+1):
            w=cen(Z)
            for j in range(1,k+1):
                w=cadd(w,cscale(cmul(b[j],g[k-j]),rational(2*k-j)))
            g.append(cscale(cmul(w,cinv(b[0])),rational(F(-1,2*k))))
        beta0=cadd(cen(square(t)),cscale(alpha,t))
        beta1=cadd(cen(mul(rational(2),t)),alpha)
        f2=cmul(beta0,g[n])
        if n>=1:f2=cadd(f2,cmul(beta1,g[n-1]))
        if n>=2:f2=cadd(f2,g[n-2])
        power=O
        for _ in range(n+1):power=mul(power,dt)
        return cscale(g[n],power),cscale(f2,power)
    h=F(1,N)
    point0=rational(h)
    point2=rational(h**3/12)
    error_scale=rational(h**5/80)
    Ib0=Ib2=cen(Z)
    def enclose(v0,v2,v4):
        out=cadd(cscale(v0,point0),cscale(v2,point2))
        bounds=[]
        for e4 in v4:
            m=max(abs(e4[0]),abs(e4[1]))
            E=mul((m,m),error_scale)[1]
            bounds.append((-E,E))
        return cadd(out,tuple(bounds))
    for j in range(N):
        mid=rational(F(2*j+1,2*N)); box=rect(F(j,N),F(j+1,N))
        a0,b0j=fjet(mid,0)
        a2,b2j=fjet(mid,2)
        a4,b4j=fjet(box,4)
        Ib0=cadd(Ib0,enclose(a0,a2,a4))
        Ib2=cadd(Ib2,enclose(b0j,b2j,b4j))
    basis[str(e)]=[Ib0,Ib2]
    common=cscale(cinv(cpow(gamma,7)),mul(rational(F(-e,6)),PI))
    side[str(e)]={}; ep[str(e)]={}
    for name in ("rational","master"):
        ch=dat["channels"][name]
        X=poly_load(ch["X"])
        endpoint=csub(primitive(t1,X),primitive(t0,X))
        period=cadd(cmul(val(ch["c0"]),Ib0),cmul(val(ch["c2"]),Ib2))
        side[str(e)][name]=cmul(common,cadd(endpoint,period))
        ep[str(e)][name]=cmul(common,endpoint)
# M = sqrt(-i) Log(1/sqrt(-i)+sqrt(1+i)).
h=mul(R2,rational(F(1,2)))
beta=cadd((h,h),csqrt((O,O),1))
assert beta[0][0]>0 and beta[1][0]>0
M=cmul((h,neg(h)),(log_pos(cmod(beta)),atan_interval(mul(beta[1],inv(beta[0])))))
# Independent bounded-cell germ check, not used to sharpen M.
def master_check(z):return cinv(csqrt((O,square(z)),1))
Mc=integrate_unit(master_check,128)
cinter(M,Mc)
r=cadd(side["1"]["rational"],side["-1"]["rational"])
q=cadd(side["1"]["master"],side["-1"]["master"])
ans=cadd(r,cmul(q,M))
print(json.dumps({"format":"ht-h2-A2-contact-directed-taylor-v1","packet_sha256":hashlib.sha256(raw).hexdigest(),
    "integer_denominator":S,"cells_per_side":N,"master_check_cells":128,
    "side_channels":side,"endpoint_channels":ep,"period_basis":basis,
    "rational_total":r,"master_coefficient_total":q,"master":M,"master_germ_check":Mc,
    "contact":ans,"nonzero_certified":any(lo>0 or hi<0 for lo,hi in ans)},sort_keys=True))
