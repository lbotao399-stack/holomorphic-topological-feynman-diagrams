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


import hashlib, numpy as np, mpmath as mp
from math import comb,factorial
from numpy.polynomial.legendre import leggauss
from itertools import product
ee=0
baseX=X; baseE=E
for lane,n,source,weighted in (
 ('A',4,['1235','1230','1250','1350','2350','12350'],[1]*5+[0]),
 ('B',6,['1452','1453','4523'],[1]*3)):
 h=11
 X=baseX+(tuple(int(i==0)-int(i==n) for i in range(6)),)
 S=[]
 for st,wt in zip(source,weighted):
    T=tuple(map(int,st))
    S.append((T+(0,),T+(n,)) if wt and n!=6 else (T+(0,),) if wt else (T,))
 w=[j%5+1 for j in range(11)];w[m]=1;w[ee]=0
 L=sy.Matrix(6,6,lambda i,j:sum(s*x[i]*x[j] for s,x in zip(w,X)))
 A_det=L.det();Cbase=L.inv();Z=sy.Matrix(X)
 eh=Z[h,:].T;eev=Z[ee,:].T
 V_e=Cbase*eev;d_e=(eev.T*V_e)[0]
 d_h0=(eh.T*Cbase*eh)[0];g=(eh.T*V_e)[0];rho=g*g/(d_e*d_h0)
 print('BASE',lane,A_det,d_e,d_h0,g,rho,flush=True)
 ys=[[] for _ in S]
 for j in range(18):
    rr=R(j,17)
    C=Cbase-rr*V_e*V_e.T/d_e
    v=C*eh; d=(eh.T*v)[0]
    C0=d*C-v*v.T;C1=v*v.T
    A0=Z*C0*Z.T; A1=Z*C1*Z.T
    B0=Z*C0;B1=Z*C1
    A={(i,j):(R(A0[i,j]),R(A1[i,j]))+(R(0),)*7 for i in range(len(X)) for j in range(len(X))}
    B={(i,j):(R(B0[i,j]),R(B1[i,j]))+(R(0),)*7 for i in range(len(X)) for j in range(6)}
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
    out=[zero for _ in S]
    for Du,Db,s in D:
      ar=scale(real(tuple(sorted((h,)+Db))),s)
      for k,V in enumerate(S):
        for T in V:out[k]=add(out[k],mul(ar,hol(Du,tuple(sorted(T)))))
    for yy,P in zip(ys,out):
      assert not P[0] and not any(P[6:])
      yy.append(sum(R(2**(2*k+1)*factorial(k)**2,factorial(2*k+1))*P[k] for k in range(1,6)))
 x,v,t=sy.symbols('x v t')
 # K_j= rational/sqrt(1-rho) + rational*arctan(sqrt(rho/(1-rho)))/sqrt(rho).
 Kh={1:(R(0),R(1))}
 for j in range(2,11):
    a,b=Kh[j-1];cc=R(2*j-3,2*j-2);x0=R((1-rho)**(j-1))/R(2*j-2)
    Kh[j]=(x0+cc*a,cc*b)
 for j in range(0,-10,-1):
    Kh[j]=(sum(R(comb(-j,k))*R(rho/(1-rho))**k/R(2*k+1) for k in range(-j+1)),R(0))
 vals=[]
 for yy in ys:
    pp=sy.Poly(sy.interpolate([(sy.Rational(j,17),y) for j,y in enumerate(yy[:-1])],x),x)
    assert pp.degree()<=16 and pp.eval(1)==yy[-1]==0
    Q,Rm=divmod(pp,sy.Poly(1-x,x));assert Rm.is_zero
    K=Counter()
    for (k,),c in sy.Poly(x*Q.as_expr(),x).terms():
        for j in range(k+1):K[k-7-j]+=R(c/rho**k)*comb(k,j)*(-1)**(k-j)
    z=[R(0),R(0)]
    for j,c in K.items():
        for i,w0 in enumerate(Kh[j]):z[i]+=w0*c
    const=2*sy.Pow(d_e*A_det,-sy.Rational(3,2))*d_h0**(-sy.Rational(17,2))
    exact=const*(z[0]/sy.sqrt(1-rho)+z[1]*sy.atan(sy.sqrt(rho/(1-rho)))/sy.sqrt(rho))
    polydigest=hashlib.sha256(str(pp.as_expr()).encode()).hexdigest()
    print('DEG,DIGEST,ATAN,FLOAT',lane,pp.degree(),polydigest,bool(z[1]),exact.evalf(30),flush=True)
    vals.append(float(exact))
    mp.mp.dps=72
    fun=sy.lambdify(t,t**2*Q.as_expr().subs(x,t*t)/(1-rho*t*t)**sy.Rational(17,2),'mpmath')
    num=mp.quad(fun,[0,mp.mpf('.5'),1])*mp.mpf(str(const.evalf(79)))
    assert abs(num-mp.mpf(str(exact.evalf(73))))<mp.mpf('1e-55')
 def direct(N):
    v,w=leggauss(N);v=(1+v)/2;w=w/2
    t,y=np.meshgrid(v,v,indexing='ij');ww=np.einsum('i,j->ij',w,w).ravel()
    t=t.ravel();y=y.ravel()
    cb=np.array(Cbase,float);ve=np.array(V_e,float).ravel()
    C=cb[None,:,:]-np.einsum('m,i,j->mij',t*t,ve,ve)/float(d_e)
    vh=np.einsum('mij,j->mi',C,np.array(X[h],float))
    dh=vh@np.array(X[h],float)
    C=C-np.einsum('m,mi,mj->mij',y*y/dh,vh,vh)
    Z0=np.array(X,float)
    B=np.einsum('ij,mjk->mik',Z0,C);AR=np.einsum('mik,jk->mij',B,Z0)
    def real(T):
        if not T:return np.ones(len(t))
        e,U=T[0],T[1:]
        return sum(AR[:,e,f]*real(U[:k]+U[k+1:]) for k,f in enumerate(U))
    def hp(M):
        out=np.zeros(len(t))
        for bits in product((0,1),repeat=5):
            if any(bits):
                out+=(1 if sum(bits)%2 else -1)*np.prod(M@np.array(bits,float),axis=-1)
        return out
    F=np.zeros((len(S),len(t)))
    for Du,Db,sg in D:
        R0=sg*real((h,)+Db)
        for i,V in enumerate(S):
            F[i]+=R0*sum(hp(B[:,Du,:][:,:,T]) for T in V)
    outer=2*t*t/(1-t*t)/float(d_e*A_det)**1.5
    inner=2/np.sqrt(dh)
    return (F*(outer*inner*ww)).sum(axis=-1)
 for N in [12,20,28]:
    vv=direct(N)
    print('DIRECT_2D_GAUSSIAN',lane,N,['%.15g'%r for r in vv],flush=True)
    if N==28:assert np.max(np.abs(vv-vals))<1e-17
