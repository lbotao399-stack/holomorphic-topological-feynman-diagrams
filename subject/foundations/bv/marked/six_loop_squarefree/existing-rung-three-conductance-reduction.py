from itertools import combinations, permutations
from collections import Counter
from fractions import Fraction as R
from functools import lru_cache
import sympy as sy
E=((0,1),(0,2),(0,3),(1,2),(1,4),(2,6),(3,5),(3,6),(4,5),(4,6),(5,6))
n=6;h=2;m=7
X=tuple(tuple(int(i==a)-int(i==b) for i in range(6)) for a,b in E)
def det(A):
    a=[list(w) for w in A];last=1;s=1
    for j in range(len(a)-1):
        k=next((k for k in range(j,len(a)) if a[k][j]),None)
        if k is None:return 0
        if k!=j:a[j],a[k]=a[k],a[j];s=-s
        q=a[j][j]
        for k in range(j+1,len(a)):
            for l in range(j+1,len(a)):
                d=a[k][l]*q-a[k][j]*a[j][l]
                assert d%last==0
                a[k][l]=d//last
        last=q
    return s*a[-1][-1]
D=[]
rem=tuple(e for e in range(11) if e!=m)
for Du in combinations(rem,5):
    A=[]
    for e,b in enumerate(X):
        x=tuple(v for i in b for v in (i,0))
        y=tuple(v for i in b for v in (0,i))
        A.extend((x,y) if e==m else (y,) if e in Du else (x,))
    q=det(A)
    if q:D.append((Du,tuple(e for e in rem if e not in Du),q))
print('SIGNED_MATROID',len(D),Counter(s for _,_,s in D),flush=True)
S=(((1,4,5,0,0),(1,4,5,0,3)),((1,2,5,0,0),(1,2,5,0,3)))
def calc(w):
    L=sy.Matrix(6,6,lambda i,j:sum(s*x[i]*x[j] for s,x in zip(w,X)))
    C=L.inv()
    Z=sy.Matrix(X)
    A=Z*C*Z.T
    B=Z*C
    @lru_cache(None)
    def real(T):
        if not T:return R(1)
        e,t=T[0],T[1:]
        return sum(R(A[e,f])*real(t[:i]+t[i+1:]) for i,f in enumerate(t))
    @lru_cache(None)
    def hol(T,U):
        if not T:return R(1)
        e,t=T[0],T[1:]
        return sum(R(B[e,f])*hol(t,U[:i]+U[i+1:]) for i,f in enumerate(U))
    out=[sum(s*real(tuple(sorted((h,)+Db)))*sum(hol(Du,tuple(sorted(v))) for v in V) for Du,Db,s in D) for V in S]
    print('EXACT_HEAT_WICK',w,L.det(),out,flush=True)
    return out
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def scale(a,c):return tuple(c*x for x in a)
def mul(a,b):
  c=[R(0)]*9
  for i,x in enumerate(a):
    if x:
      for j,y in enumerate(b[:9-i]):
        if y:c[i+j]+=x*y
  return tuple(c)
one=(R(1),)+(R(0),)*8
zero=(R(0),)*9

ee=0
w=[j%5+1 for j in range(11)];w[m]=1;w[ee]=w[h]=0
L=sy.Matrix(6,6,lambda i,j:sum(s*x[i]*x[j] for s,x in zip(w,X)))
A_det=L.det()
Cbase=L.inv();Z=sy.Matrix(X)
eh=Z[h,:].T;eev=Z[ee,:].T
V_e=Cbase*eev;d_e=(eev.T*V_e)[0]
d_h0=(eh.T*Cbase*eh)[0]
g=(eh.T*V_e)[0]
rho=g*g/(d_e*d_h0)
print('BASE',A_det,d_e,d_h0,g,rho,flush=True)
ys=[[],[]]
for j in range(18):
    r=R(j,17)
    C=Cbase-r*V_e*V_e.T/d_e
    v=C*eh; d=(eh.T*v)[0]
    C0=d*C-v*v.T;C1=v*v.T
    A0=Z*C0*Z.T; A1=Z*C1*Z.T
    B0=Z*C0;B1=Z*C1
    A={(i,j):(R(A0[i,j]),R(A1[i,j]))+(R(0),)*7 for i in range(len(E)) for j in range(len(E))}
    B={(i,j):(R(B0[i,j]),R(B1[i,j]))+(R(0),)*7 for i in range(len(E)) for j in range(6)}
    @lru_cache(None)
    def real(T):
        if not T:return one
        e,t=T[0],T[1:];out=zero
        for i,f in enumerate(t):out=add(out,mul(A[e,f],real(t[:i]+t[i+1:])))
        return out
    @lru_cache(None)
    def hol(T,U):
        if not T:return one
        e,t=T[0],T[1:];out=zero
        for i,f in enumerate(U):out=add(out,mul(B[e,f],hol(t,U[:i]+U[i+1:])))
        return out
    out=[zero,zero]
    for Du,Db,s in D:
      ar=scale(real(tuple(sorted((h,)+Db))),s)
      for k,V in enumerate(S):
        for T in V:out[k]=add(out[k],mul(ar,hol(Du,tuple(sorted(T)))))
    for yy,P in zip(ys,out):
      assert not P[0] and not any(P[6:])
      yy.append(sum(4*P[k]/(4*k*k-1) for k in range(1,6)))
    print('point',j,flush=True)
x,v,t=sy.symbols('x v t')
Jh={1:(R(0),R(1))}
for j in range(2,11):
    a,b=Jh[j-1];cc=R(2*j-3,2*j-2);x0=R((1-rho)**(1-j))/R(2*j-2)
    Jh[j]=(x0+cc*a,cc*b)
from math import comb
for j in range(0,-10,-1):
    Jh[j]=(sum(R(comb(-j,k))*(-R(rho))**k/R(2*k+1) for k in range(-j+1)),R(0))
for yy in ys:
    pp=sy.Poly(sy.interpolate([(sy.Rational(j,17),y) for j,y in enumerate(yy[:-1])],x),x)
    assert pp.degree()<=16 and pp.eval(1)==yy[-1]==0
    Q,Rm=divmod(pp,sy.Poly(1-x,x));assert Rm.is_zero
    F=sy.Poly(sy.expand((x*Q.as_expr()).subs(x,(1-v)/rho)),v)
    z=[R(0),R(0)]
    for (j,),c in F.terms():
        for i,w in enumerate(Jh[10-j]):z[i]+=w*R(c)
    const=2*sy.Pow(d_e*A_det,-sy.Rational(3,2))*d_h0**-10
    exact=const*(z[0]+z[1]*sy.atanh(sy.sqrt(rho))/sy.sqrt(rho))
    from hashlib import sha256
    polydigest=sha256(str(pp.as_expr()).encode()).hexdigest()
    print('DEG,DIGEST,EXACT,FLOAT',pp.degree(),polydigest,z,exact.evalf(30),flush=True)
    assert z[1]
    import mpmath as mp
    mp.mp.dps=80
    fun=sy.lambdify(t,t**2*Q.as_expr().subs(x,t*t)/(1-rho*t*t)**10,'mpmath')
    num=mp.quad(fun,[0,mp.mpf('.5'),1])*mp.mpf(str(const.evalf(85)))
    assert abs(num-mp.mpf(str(exact.evalf(81))))<mp.mpf('1e-65')

import numpy as np
from numpy.polynomial.legendre import leggauss
from itertools import product
def direct(N):
    v,w=leggauss(N);v=(1+v)/2;w=w/2
    t,y=np.meshgrid(v,v,indexing='ij');ww=np.einsum('i,j->ij',w,w).ravel()
    t=t.ravel();y=y.ravel()
    cb=np.array(Cbase,float);ve=np.array(V_e,float).ravel()
    C=cb[None,:,:]-np.einsum('m,i,j->mij',t*t,ve,ve)/float(d_e)
    vh=np.einsum('mij,j->mi',C,np.array(X[h],float))
    dh=vh@np.array(X[h],float)
    C=C-np.einsum('m,mi,mj->mij',(1-y*y)/dh,vh,vh)
    Z0=np.array(X,float)
    B=np.einsum('ij,mjk->mik',Z0,C);AR=np.einsum('mik,jk->mij',B,Z0)
    def real(T):
        if not T:return np.ones(len(t))
        e,U=T[0],T[1:]
        return sum(AR[:,e,f]*real(U[:k]+U[k+1:]) for k,f in enumerate(U))
    def hp(M):
        # 5x5 Ryser, independent from the exact recursive Wick pairing.
        out=np.zeros(len(t))
        for bits in product((0,1),repeat=5):
            if any(bits):
                out+=(1 if sum(bits)%2 else -1)*np.prod(M@np.array(bits,float),axis=-1)
        return out
    F=np.zeros((2,len(t)))
    for Du,Db,sg in D:
        R=sg*real((h,)+Db)
        for i,V in enumerate(S):
            F[i]+=R*sum(hp(B[:,Du,:][:,:,T]) for T in V)
    outer=2*t*t/(1-t*t)/float(d_e*A_det)**1.5
    inner=2*(1-y*y)/(y*y*dh*dh)
    return (F*(outer*inner*ww)).sum(axis=-1)
for N in [12,20,28]:print('DIRECT_2D_GAUSSIAN',N,['%.15g'%r for r in direct(N)],flush=True)
