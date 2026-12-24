

import numpy as np
p=64013; H=25; n=16
inv=lambda x:pow(int(x)%p,-1,p)
def matinv(X):
 m=len(X); A=np.hstack((X.copy()%p,np.eye(m,dtype=np.int64)))
 for i in range(m):
  j=next(j for j in range(i,m) if A[j,i])
  A[[i,j]]=A[[j,i]]; A[i]=(A[i]*inv(A[i,i]))%p
  C=A[:,i].copy(); C[i]=0; A=(A-C[:,None]*A[i,:])%p
 return A[:,m:]
mul=lambda a,b:np.convolve(a,b)%p
def add(a,b):
 c=np.zeros(max(len(a),len(b)),dtype=np.int64)
 c[:len(a)]+=a;c[:len(b)]+=b
 return c%p
def dx(a):return (a[1:]*np.arange(1,len(a)))%p if len(a)>1 else np.zeros(1,dtype=np.int64)
mon=lambda j:np.eye(1,j+1,j,dtype=np.int64)[0]
def col(c):return np.pad(c,(0,11-len(c)))
half=inv(2)

def data(h,k):
 g=[np.array([k-b-c,h+b*c,-k*h])%p for b,c in ((2,3),(1,3),(1,2))]
 f=mul(g[0],mul(g[1],g[2])); fp=dx(f)
 def fd(z):
  r=np.zeros(7,dtype=np.int64)
  for i in range(3):r=add(r,mul(z,mul(g[(i+1)%3],g[(i+2)%3])))
  return r
 T=np.array([col(add(mul(dx(mon(i)),f),-half*mul(mon(i),fp))) for i in range(6)]+[col(mul(mon(i),f)) for i in range(5)]).T
 def rhs(F):return np.array([col(-half*mul(mon(i),F)) for i in range(5)]).T
 rc=col(half*add(mul(add(g[0],g[1]),f),-mul(mul(g[0],g[1]),mul(g[0],g[1]))))
 return T,rhs(fd(np.array([0,1,-k])%p)),rhs(fd(np.array([1,0,-h])%p)),rc
VI=matinv(np.array([[pow(i,j,p) for j in range(5)] for i in range(5)],dtype=np.int64))
def jet(h,k):
 arr=[data(h+i,k) for i in range(5)]
 ts=np.array([v[0] for v in arr]); ns=np.array([np.column_stack((v[1],v[3])) for v in arr]); 
 ts=(VI@ts.reshape(5,-1)).reshape(ts.shape)%p; ns=(VI@ns.reshape(5,-1)).reshape(ns.shape)%p
 assert not np.any(ts[4])
 X=[]; M=matinv(ts[0])
 for i in range(n):
  r=ns[i].copy() if i<5 else np.zeros_like(ns[0])
  for j in range(1,min(i+1,4)):r=(r-ts[j]@X[i-j])%p
  X.append((M@r)%p)
 A=(M@arr[0][2])[6:,:].T%p; A=(A-half*inv(k)*np.eye(5,dtype=np.int64))%p
 X=np.array(X)[:,6:,:]
 return X[:,:,:5].transpose(0,2,1),A,X[:,:,5]

def product(X,Y,N):
 return np.array([sum((X[j]@Y[i-j] for j in range(i+1)), start=np.zeros(X.shape[1:-1]+Y.shape[2:],dtype=np.int64))%p for i in range(N)])
def sc(p0,p1,P):
 R=(p0*P.copy())%p
 R[1:] = (R[1:]+p1*P[:-1])%p
 return R

def inputrows(h,k):
 B,A,U=jet(h,k)
 G1=np.array([k-5,h+6,-h*k]);G2=np.array([k-4,h+3,-h*k]);Gd=np.array([0,1,-k])
 Q=np.zeros((n,5),dtype=np.int64)
 Q[:3]=np.array([-mul(G1,G2),-add(mul(Gd,G2),mul(G1,Gd)),-mul(Gd,Gd)])%p
 c=k*Q%p
 def hd(c):
  m=len(c)-1
  return (c[1:]*np.arange(1,m+1)[:,None]+product(c,B,m))%p
 c1=hd(c); c2=hd(c1)
 r=(c[:-2]+4*sc(h,1,c1[:-1])+4*inv(3)*sc(h,1,sc(h,1,c2))+2*inv(3)*sc(h,1,U[:-2]))%p
 rows=[r[0]]
 for i in range(11):r=hd(r);rows.append(r[0])
 return np.array(rows), A
import sympy as sy
from math import comb
D=[np.array([(H+b*c)**2,-4*H*(b+c),4*H],dtype=np.int64) for b,c in [(2,3),(1,3),(1,2)]]
def pm(a,b):return np.convolve(a,b)%p
Dprod=pm(pm(D[0],D[1]),D[2]);Dq=np.array([1],dtype=np.int64)
for _ in range(13):Dq=pm(Dq,Dprod)
Da=pm(pm(pm(np.array([0,0,1]),np.array([-6,11,-6,1])),Dprod),np.array([1]))
# raw geometric A already includes scalar -1/2κ, not exponential +1
def ev(a,k):
 b=0
 for x in reversed(a):b=(b*k+int(x))%p
 return b
Kappa=[];YY=[];ZZ=[]
for k in range(4,p):
 qd=ev(Dq,k);ad=ev(Da,k)
 if not (qd and ad):continue
 q,a=inputrows(H,k); Kappa.append(k);YY.append(q*qd%p);ZZ.append((a+np.eye(5,dtype=np.int64))*ad%p)
 if len(Kappa)==82:break
def interp(Y,L):
 X=np.array([[pow(k,j,p) for j in range(L)] for k in Kappa[:L]],dtype=np.int64)
 return ((matinv(X)@np.array(Y[:L]).reshape(L,-1)).reshape((L,)+Y[0].shape)%p)
Qcoef=interp(YY,82);Acoef=interp(ZZ,12)
# change to global κ^e, e4=1; slots store (numerator,denominator)
e=[0,0,0,0,1]
def pad(a,e):return np.pad(a,(e,0))
A=[]
for i in range(5):
 row=[]
 for j in range(5):
  t=e[i]-e[j]; n=Acoef[:,i,j];d=Da
  if t>=0:n=pad(n,t)
  else:d=pad(d,-t)
  if i==j and e[i]:
   n=(pad(n,1)+np.pad(d,(0,len(n)+1-len(d)))*e[i])%p
   d=pad(d,1)
  row.append((n,d))
 A.append(row)
def translate(a,k):
 # ascending Taylor coefficients at ordinary integer k.
 b=np.zeros(len(a),dtype=np.int64)
 for i,c in enumerate(a):b[:i+1]=(b[:i+1]+int(c)*np.array([comb(i,j)*pow(k,i-j,p)%p for j in range(i+1)]))%p
 return b
def divseries(a,b,lo,hi):
 if not np.any(a):return {j:0 for j in range(lo,hi+1)}
 aa=np.flatnonzero(a)[0];bb=np.flatnonzero(b)[0];shift=aa-bb
 q=[]; bi=inv(b[bb])
 for j in range(max(0,hi-shift+1)):
  q.append(((int(a[aa+j]) if aa+j<len(a) else 0)-sum(int(b[bb+i])*q[j-i] for i in range(1,min(j+1,len(b)-bb))))*bi%p)
 return {j:q[j-shift] if j>=shift else 0 for j in range(lo,hi+1)}
def finite(pair,k,lo,hi):return divseries(translate(pair[0],k),translate(pair[1],k),lo,hi)
def infinite(pair,lo,hi):
 n,d=pair
 return divseries(np.pad(n[::-1],(len(d)-len(n),0)) if len(d)>=len(n) else n[::-1], np.pad(d[::-1],(len(n)-len(d),0)) if len(n)>=len(d) else d[::-1],lo,hi)
def amat(f):
 Z=[[f(A[i][j]) for j in range(5)] for i in range(5)]
 return {z:np.array([[Z[i][j][z] for j in range(5)] for i in range(5)],dtype=np.int64) for z in Z[0][0]}
roots=[0,1,2,3]
for d in D:
 a,b,c=map(int,d[::-1]);r=int(sy.sqrt_mod((b*b-4*a*c)%p,p));roots.extend([((-b+r)*inv(2*a))%p,((-b-r)*inv(2*a))%p])
assert len(set(roots))==10;print('roots',roots,flush=True)
Af=[amat(lambda f:finite(f,k,-1,12)) for k in roots]; Ai=amat(lambda f:infinite(f,0,3))
I=np.eye(5,dtype=np.int64)
def column(j):
 Q=[(Qcoef[:,j,i],pad(Dq,e[i])) for i in range(5)]
 Qf=[[finite(t,k,-13,-1) for t in Q] for k in roots]
 Qi=[infinite(t,-3,0) for t in Q]
 pf=[]
 for A,q in zip(Af,Qf):
  V={}
  for m in range(12,0,-1):
   r=(np.array([a[-m-1] for a in q])-sum((V[s]@A[s-m-1] for s in range(m+1,13)),start=np.zeros(5,dtype=np.int64)))%p
   V[m]=r@matinv((A[-1]-m*I)%p)%p
  pf.append(V)
 Pi={4:np.zeros(5,dtype=np.int64)}
 inv0=matinv(Ai[0])
 for m in range(3,-1,-1):
  r=(np.array([a[-m] for a in Qi])-(m+1)*Pi[m+1]-sum((Pi[s]@Ai[s-m] for s in range(m+1,4)),start=np.zeros(5,dtype=np.int64)))%p
  Pi[m]=r@inv0%p
 out=[]
 for i,(k,A,q) in enumerate(zip(roots,Af,Qf)):
  w0=sum((Pi[s]*pow(k,s,p) for s in range(4)),start=np.zeros(5,dtype=np.int64))%p
  for j,l in enumerate(roots):
   if i!=j:w0=(w0+sum((pf[j][m]*pow(inv(k-l),m,p) for m in range(1,13)),start=np.zeros(5,dtype=np.int64)))%p
  out.extend((np.array([a[-1] for a in q])-w0@A[-1]-sum((pf[i][m]@A[m-1] for m in range(1,13)),start=np.zeros(5,dtype=np.int64)))%p)
 return out
B=np.array([column(j) for j in range(12)],dtype=np.int64).T
for j in range(11):
 nz=np.flatnonzero(B[j:,j]);assert len(nz);v=j+nz[0];B[[v,j]]=B[[j,v]]
 B[j]=(B[j]*inv(B[j,j]))%p
 for i in range(j+1,len(B)):B[i]=(B[i]-B[i,j]*B[j])%p
assert np.all(B[11:,-1]==0)
z=np.zeros(11,dtype=np.int64)
for j in reversed(range(11)):z[j]=(B[j,-1]-B[j,j+1:11]@z[j+1:])%p
ans=[int(-v%p) for v in z]+[1]
print('50-coordinate matrix',B.shape,'rank',11,'E11',ans,flush=True)


# coefficient map from analytic primitive jets w0..w3 to q_-1..q_2 at κ=0.
T=np.zeros((20,20),dtype=np.int64)
A=Af[0]
for n0 in range(4):
 T[5*n0:5*n0+5,5*n0:5*n0+5]=(A[-1]+n0*I).T%p
 for i in range(n0):
  T[5*n0:5*n0+5,5*i:5*i+5]=A[n0-1-i].T
C=[]
for i in range(5):
 u=np.zeros(20,dtype=np.int64);u[i]=1;C.append(u)
for k,A in zip(roots[1:],Af[1:]):
 S=A[-1];u=next(row for row in S if np.any(row))%p
 C.append(np.concatenate([np.zeros(5,dtype=np.int64)]+[-u*pow(inv(k),j+1,p)%p for j in range(3)]))
def rank(B):
 B=B.copy();r=0
 for j in range(B.shape[1]):
  nz=np.flatnonzero(B[r:,j])
  if not len(nz):continue
  w=r+nz[0];B[[r,w]]=B[[w,r]]
  z=B[r]*inv(B[r,j])%p;B[r+1:]=(B[r+1:]-B[r+1:,j,None]*z)%p;r+=1
 return r
print('κ0 map rank',rank(T),'augmented',rank(np.column_stack((T,np.array(C).T)))), 
assert rank(T)==17 and rank(np.column_stack((T,np.array(C).T)))==20

