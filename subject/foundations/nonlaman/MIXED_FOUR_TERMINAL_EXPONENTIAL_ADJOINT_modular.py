
import sys,zlib,base64,sympy as s,numpy as np
h=s.symbols('h')
import json,hashlib
from pathlib import Path
raw=zlib.decompress(base64.b64decode(Path(sys.argv[1]).read_bytes()))
assert hashlib.sha256(raw).hexdigest()=="9d819a33e851055049a95511023512434b48234c04416554c3a8c1fc4fc821e2"
G=s.Matrix([[s.sympify(a,locals={'h':h})/s.sympify(b,locals={'h':h}) for a,b in row]for row in json.loads(raw)])
p=int(sys.argv[2]);n=13
cv=lambda a:int(a.p)*pow(int(a.q),-1,p)%p
F=[[[list(map(cv,s.Poly(t,h,domain=s.QQ).all_coeffs())) for t in s.fraction(c)] for c in row] for row in G.tolist()]
def ev(t,h):
 v=0
 for a in t:v=(v*h+a)%p
 return v
C=[];pts=[]
for x in range(1,100):
 if any(not ev(b,x) for row in F for a,b in row) or any((x+j)%p==0 for j in (2,3,6)):continue
 A=np.array([[ev(a,x)*pow(ev(b,x),-1,p)%p for a,b in row] for row in F],dtype=np.int64).T
 A-=3*sum(pow(x+j,-1,p) for j in (2,3,6))%p*np.eye(11,dtype=np.int64)
 q=np.array([pow(x,j,p) for j in range(n+1)],dtype=np.int64)
 d=np.array([j*pow(x,j-1,p)%p if j else 0 for j in range(n+1)],dtype=np.int64)
 C.append((A[:,:,None]*q+np.eye(11,dtype=np.int64)[:,:,None]*d).reshape(11,-1)%p);pts.append(x)
 if len(C)==18:break
B=np.vstack(C);r=0;orig=list(range(len(B)));det=1
for j in range(B.shape[1]):
 nz=np.flatnonzero(B[r:,j])
 if not len(nz):continue
 w=r+nz[0];B[[w,r]]=B[[r,w]];orig[w],orig[r]=orig[r],orig[w];det=det*int(B[r,j])%p
 b=B[r]*pow(int(B[r,j]),-1,p)%p
 B[r+1:]=(B[r+1:]-B[r+1:,j,None]*b)%p;r+=1
print('EXACT MODULAR EVALUATION adjoint box',p,pts,r,B.shape,flush=True)
assert r==B.shape[1]
print('ordered selected row list',orig[:r],flush=True);print('minor determinant',det,flush=True)

