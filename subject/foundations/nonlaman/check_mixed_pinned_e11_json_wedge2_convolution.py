import sys,base64,zlib,json,hashlib
from pathlib import Path
from itertools import combinations
from math import comb
import numpy as np
import sympy as s
h,t=s.symbols('h t')
blob=zlib.decompress(base64.b64decode(Path(sys.argv[1]).read_text()))
assert hashlib.sha256(blob).hexdigest()=='9d819a33e851055049a95511023512434b48234c04416554c3a8c1fc4fc821e2'
data=json.loads(blob)
G=s.Matrix([[s.sympify(v[0],locals={'h':h})/s.sympify(v[1],locals={'h':h}) for v in row] for row in data])
assert G.shape==(11,11)
p,a=tuple(map(int,sys.argv[2:])) if len(sys.argv)>2 else (65537,5)
assert s.isprime(p) and 40*11*(p-1)**2<2**63
M=-G.T;K=39;n=11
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

c=np.array(list(combinations(range(n),2)),dtype=np.int64)
I,J=c.T[:,:,None];U,V=c.T[:,None,:]
D=s.Poly(((a+t+2)*(a+t+3)*(a+t+6))**6,t)
H=np.zeros((len(c),len(c)),dtype=np.int64)
for k in range(D.degree()+1):
 cc=int(D.nth(k))%p
 if not cc:continue
 m=K-k
 W=np.zeros_like(H)
 for i in range(m+1):
  j=m-i
  W=(W+P[i,I,U]*P[j,J,V]-P[i,I,V]*P[j,J,U])%p
 H=(H+cc*W)%p
pivot=1;sign=1
for j in range(len(c)):
 qs=np.flatnonzero(H[j:,j]);assert len(qs)>0
 r=j+qs[0]
 if r!=j:
  H[[j,r]]=H[[r,j]]
  sign=-sign
 v=int(H[j,j]);pivot=pivot*v%p
 H[j+1:]=(H[j+1:]-H[j+1:,j,None]*(H[j]*pow(v,-1,p)%p))%p
ordered=sign*pivot%p
if (p,a)==(65537,5):assert pivot==18129
if (p,a)==(786433,7):assert pivot==426996
print('rank',len(c),'pivot-order',pivot,'ordered',ordered,'p,h0',p,a)
