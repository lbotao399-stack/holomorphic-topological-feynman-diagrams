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
from math import factorial,comb
from functools import lru_cache
def C(x):return cen(rational(x))
def cs(z,q):return cscale(z,rational(q))
def cm(a,b):return cmul(a,b)
def ca(a,b):return cadd(a,b)
def cneg(a):return tuple(map(neg,a))
def cd(a,b):return cm(a,cinv(b))
def cp(a,n):return cpow(a,n) if n>=0 else cpow(cinv(a),-n)
def trig(v):
    x=mul(PI,rational(v)); assert max(map(abs,x))<3*S
    def ts(par):
        acc=Z; xx=O
        for j in range(161):
            if j%2==par: acc=add(acc,mul(xx,rational(F((-1)**(j//2),factorial(j)))))
            xx=mul(xx,x)
        e=rational(F(3**161,factorial(161)))[1]
        return add(acc,(-e,e))
    return ts(0),ts(1)
B=mul(rational(F(3,2)),inv(R2)); assert B[0]>rational(F(21,20))[1] and B[1]<rational(F(9,8))[0]
a=trig(F(801,2000)); b=cneg(trig(F(2403,4000))); b=cscale((neg(b[0]),b[1]),B)
assert b[1][1]<rational(F(-4,5))[0]
T=ca(ca(a,b),cm(a,b)); beta=cd(b,a);kap=neg(beta[0])
r=mul(trig(F(1,800))[1],inv(mul(rational(4),mul(B,a[1]))))
width=20
r0=r
# A canonical exact dyadic slab about the enclosed algebraic central r.
lo=mul(r0,rational(1-F(1,2**width)))[0]
hi=mul(r0,rational(1+F(1,2**width)))[1]
r=(lo,hi)
assert lo>0 and rational(F(99,100))[1]<mul((lo,lo),inv(r0))[0]
assert mul((hi,hi),inv(r0))[1]<rational(F(101,100))[0]
assert rational(F(1,3200))[1]<r[0]<=r[1]<rational(F(1,640))[0]
assert kap[0]>S and T[0][0]>S//2 and T[1][1]<0 and cmod(T)[1]<4*S
K=ca(C(1),cscale(b,mul(rational(2),r))); X=mul(rational(2),mul(kap,r0))
root=cd(cneg(cscale(beta,r)),K)
assert F(2)*F(9,8)*F(101,100)*F(1,640)<F(1,256)
assert F(9,8)*F(4,800)+F(9,8)/255<F(1,64)
assert (1-F(1,64))*F(99,100)>F(1,2) and (F(9,8)+F(1,64))*F(101,100)<F(3,2)
assert F(9,8)*(F(5,1280)+F(101,64000)+F(5,1280)*F(101,64000))+F(5,2560)+F(9,8)*F(101,128000)<F(1,40)
assert (1+F(1,256))*F(5,2)+F(9,8)*F(101,100)<4
assert F(101,100)/64<F(1,4) and mul(X,inv(r0))[0]>rational(F(3,2))[1]
assert root[0][0]>0 and root[0][1]<X[0] and root[1][1]<0
Do=ca(cscale(K,X),cscale(beta,r))
assert Do[0][0]>0 and rational(F(1,6400))[1]<cmod(Do)[0] and cmod(Do)[1]<S//64
def rsqrt(u):
    R=cmod(u); x=sqrt(mul(add(R,u[0]),rational(F(1,2))))
    assert x[0]>0
    return x,mul(u[1],inv(mul(rational(2),x)))
sf=cneg(rsqrt(Do)); Ahalf=cs(a,F(1,2)); aroot=rsqrt(Ahalf)
x0=cd(cneg(cscale(beta,r)),K); x1=cd(Do,K)
az=[cm(a,x0),cm(a,x1)]
amz=[cm(a,ca(C(1),cneg(x0))),cneg(cm(a,x1))]
b1z=cscale(b,sub(O,r));p0=cm(a,ca(b1z,C(F(1,2))))
V0=ca(cm(p0,ca(C(1),cneg(x0))),cs(b1z,F(1,2)))
V1=cneg(cm(p0,x1)); assert V0[1][1]<0
Vedge=ca(ca(cm(a,b),Ahalf),cs(b,F(1,2)))
dx=mul(add(rational(F(1,16)),mul(B,r)),inv(cmod(K)))
assert dx[1]<rational(F(1,12))[0] and cmod(Vedge)[0]>S//2
pert=add(mul(B,add(add(dx,r),mul(dx,r))),add(mul(dx,rational(F(1,2))),mul(mul(B,r),rational(F(1,2)))))
assert pert[1]<S//4 and add(cmod(Vedge),pert)[1]<2*S
assert mul(mul(r,B),rational(F(3,2)))[1]<mul(sub(B,O),rational(F(1,2)))[0]
rootT=rsqrt(T); root1T=rsqrt(ca(C(1),T))
Q=cd(ca(C(1),root1T),rootT); assert Q[0][0]>0 and Q[1][0]>0
master=cm(rootT,(log_pos(cmod(Q)),atan_interval(mul(Q[1],inv(Q[0])))))
def padd(a,b):
    z=[C(0)]*max(len(a),len(b))
    for i,x in enumerate(a):z[i]=ca(z[i],x)
    for i,x in enumerate(b):z[i]=ca(z[i],x)
    return z
def pm(a,b):
    z=[C(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b):z[i+j]=ca(z[i+j],cm(x,y))
    return z
@lru_cache(None)
def ipow(j):
    if j==1:return (),F(1)
    if j<=0:return tuple((F(comb(-j,h),2*h+1),-h,0) for h in range(-j+1)),F(0)
    a,b=ipow(j-1); r=j-1; q=F(2*j-3,2*j-2)
    return ((F(1,2*r),r,-r),*((q*x,i,m) for x,i,m in a)),q*b
bb=ca(C(1),b); aa=ca(C(1),a)
assert cmod(bb)[0]>S//4 and cmod(aa)[0]>S//4
@lru_cache(None)
def ch(k,l):
    al=F(3,2)+k; be=1/al
    for h in range(1,6-k):be*=h/(al+h)
    M,N=k+1,l+1
    out=C(0); m1=m2=F(0)
    for h in range(7-N):
        z0=2*be*comb(6-N,h)*(-1)**h
        for j in range(N+h+1):
            u,v=ipow(7-M-j); c=z0*comb(N+h,j)*(-1)**(N+h-j); q=k+l+h
            def mon(i,m):return cm(cm(cp(T,q+i),cp(bb,l-k+5+m)),cp(aa,5+m))
            def bound(i,m):return 4**(abs(q+i)+abs(l-k+5+m)+abs(5+m))
            for z,i,m in u:
                out=ca(out,cs(mon(i,m),c*z));m1+=abs(c*z)*bound(i,m)
            if v:
                out=ca(out,cs(cm(master,mon(0,0)),c*v));m2+=abs(c*v)*bound(0,0)
    return out,max(m1,m2)
widths=[az,[cscale(b,r)],[C(F(1,2))],amz,[b1z],[C(F(1,2))],[C(0),cm(Ahalf,Do)],[V0,V1]]
@lru_cache(None)
def wp(i,n):
    return [C(1)] if not n else pm(wp(i,n-1),widths[i])
Brow=F(0); buckets={}
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='9b59041716ee799325247f7e348585701ac9048d8d49357ddce509d3879bab75'
rows=raw.splitlines();assert len(rows)==15843 and rows[0]==b'i\tj\tk\tl\tm\tn\tp\tq\tr\ts\tc'
for line in rows[1:]:
    i,j,k,l,m,n,p,q,rc,sc,c=map(int,line.split())
    chn,bd=ch(rc,sc); Brow+=abs(c)*2**(i+j+k+l+m+n+p+q)*bd
    s=cs(cm(cm(cm(wp(1,j)[0],wp(2,k)[0]),cm(wp(4,m)[0],wp(5,n)[0])),chn),c)
    key=i,l,p,q
    buckets[key]=ca(buckets.get(key,C(0)),s)
assert len(buckets)==868
pp=[]
for (i,l,p,q),v in buckets.items():
    poly=pm(pm(wp(0,i),wp(3,l)),wp(7,q))
    c=cm(v,cp(widths[6][1],p))
    pp=padd(pp,[C(0)]*p+[cm(c,z) for z in poly])
assert len(pp)<=15
v0=cinv(cm(cp(V0,5),rsqrt(V0)));vr=cd(V1,V0)
b=Brow.__ceil__().bit_length();N=max(6,(82+b+80+1)//2)
vk=[v0]
for n in range(N-1):vk.append(cs(cm(vk[-1],vr),F(-11-2*n,2*n+2)))
cv=pm(pp,vk)[:N];assert len(cv)==N
z=C(0)
for n,c in enumerate(cv):z=ca(z,cs(c,F(2,2*n-9)))
z=cd(cm(z,cp(Do,-4)),cm(cm(cp(Ahalf,5),aroot),cm(K,sf)))
e=rational(F(1,2**80))[1]
z=tuple(add(v,(-e,e)) for v in z)
print('exact fixed-X strip r bounds over S',r,'and X enclosure',X)
print('buckets numerator-degree majorant-bits Taylor-terms',len(buckets),len(pp)-1,b,N)
print('primitive exact dyadic rect',z,'scale',S)
print('decimal diagnostics',[[float(F(x,S)) for x in t] for t in z])
assert all(v[1]<0 for v in z),'both components must be negative'
# Orient x and r increasingly: the outgoing primitive difference is -2 P.
width_exact=hi-lo
R=[(-2*v[1]*width_exact,-2*v[0]*width_exact) for v in z]
assert all(v[0]>0 for v in R)
print('transport minus fresh exact signed compact-strip rect',R,'scale',S*S)
print('strip decimal diagnostics',[[float(F(x,S*S)) for x in t] for t in R])
print('PASS: nonzero fresh outgoing one-edge primitive, not a glued physical result')
