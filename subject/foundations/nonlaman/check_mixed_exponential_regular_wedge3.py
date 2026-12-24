
import sys,zlib,base64, numpy as np, sympy as s
from itertools import combinations
from math import comb
h=s.symbols('h');G=s.Matrix(s.sympify(zlib.decompress(base64.b64decode(sys.argv[1])).decode(),locals={'h':h}))
M=-G.T;p=65537;a=5;K=58;B=57;N=256;n=11
cv=lambda a:int(a.p)*pow(int(a.q),-1,p)%p
def sh(f):
 out=[0]*(K+1)
 for (j,),c0 in s.Poly(f,h,domain=s.QQ).terms():
  c=cv(c0)
  for k in range(min(j,K)+1):out[k]=(out[k]+c*comb(j,k)*pow(a,j-k,p))%p
 return out
A=np.zeros((K+1,n,n),dtype=np.int64)
for i in range(n):
 for j in range(n):
  x,y=map(sh,s.fraction(M[i,j])); assert y[0]
  b=[];z=pow(y[0],-1,p)
  for k in range(K+1):b.append((x[k]-sum(y[l]*b[k-l] for l in range(1,k+1)))*z%p)
  A[:,i,j]=b
P=np.zeros((K+1,n,n),dtype=np.int64);P[0]=np.eye(n,dtype=np.int64)
for k in range(K):
 P[k+1]=(sum((A[l]@P[k-l] for l in range(k+1)),start=np.zeros((n,n),dtype=np.int64))%p)*pow(k+1,-1,p)%p
c=np.array(list(combinations(range(n),3)),dtype=np.int64)
I,J,L=c.T[:,:,None];U,V,W=c.T[:,None,:]
C=np.zeros((K-B,len(c),len(c)),dtype=np.int64)
assert 3*K+27<N
omega=pow(3,(p-1)//N,p);assert pow(omega,N,p)==1 and pow(omega,N//2,p)!=1
z=1
for g in range(N):
 Y=np.zeros((n,n),dtype=np.int64)
 for v in P[::-1]:Y=(Y*z+v)%p
 A1=(Y[I,U]*Y[J,V]-Y[I,V]*Y[J,U])%p
 A2=(Y[I,W]*Y[J,U]-Y[I,U]*Y[J,W])%p
 A3=(Y[I,V]*Y[J,W]-Y[I,W]*Y[J,V])%p
 E=(A1*Y[L,W]+A2*Y[L,V]+A3*Y[L,U])%p
 d=pow((a+z+2)*(a+z+3)*(a+z+6)%p,9,p)
 weights=np.array([d*pow(z,-k,p)%p for k in range(B+1,K+1)],dtype=np.int64)
 C=(C+weights[:,None,None]*E)%p
 z=z*omega%p
C=C*pow(N,-1,p)%p
# Independent coefficient convolution on three entries, not using evaluation roots.
for rr,cc in [(0,0),(12,137),(164,30)]:
 rows=c[rr];cols=c[cc]; from itertools import permutations
 Dp=sh((h+2)**9*(h+3)**9*(h+6)**9)
 w=np.zeros(K+1,dtype=np.int64)
 for sig in permutations(range(3)):
  sign=(-1)**sum(sig[i]>sig[j] for i in range(3) for j in range(i+1,3))
  f=np.ones(1,dtype=np.int64)
  for j in range(3):f=np.convolve(f,P[:,rows[j],cols[sig[j]]])[:K+1]%p
  w=(w+sign*f)%p
 assert int(np.convolve(w,np.asarray(Dp,dtype=np.int64))[K]%p)==C[0,rr,cc]
print("each block rank:",flush=True)
def rk(H):
 H=H.copy();r=0;det=1;rows=list(range(len(H)))
 for j in range(H.shape[1]):
  nz=np.flatnonzero(H[r:,j])
  if not len(nz):continue
  w=r+nz[0];H[[r,w]]=H[[w,r]];rows[r],rows[w]=rows[w],rows[r]
  t=int(H[r,j]);det=det*t%p;v=H[r]*pow(t,-1,p)%p
  H[r+1:]=(H[r+1:]-H[r+1:,j,None]*v)%p;r+=1
 return r,det,rows[:r]
for m in range(1,1+len(C)):
 r,u,v=rk(C[:m].reshape(-1,len(c)));print(m,r,u,flush=True)
 assert r==165 and u==60910

