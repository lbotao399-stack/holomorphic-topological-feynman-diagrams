
import sys,zlib,base64
import sympy as s
from sympy.polys.matrices import DomainMatrix
h,p=s.symbols('h p');Q=s.QQ;K=Q.frac_field(p);P=K.gens[0]
import json,hashlib
from pathlib import Path
raw=zlib.decompress(base64.b64decode(Path(sys.argv[1]).read_bytes()))
assert hashlib.sha256(raw).hexdigest()=="9d819a33e851055049a95511023512434b48234c04416554c3a8c1fc4fc821e2"
G=s.Matrix([[s.sympify(a,locals={'h':h})/s.sympify(b,locals={'h':h}) for a,b in row]for row in json.loads(raw)])
M=-G.T
def jet(M,a,lo,hi):
 # Laurent coefficients, infinity uses t=1/h and transformed -M(1/t)/t^2.
 out={j:s.zeros(M.rows) for j in range(lo,hi+1)}
 from math import comb
 def expand(z,ni):
  if a=='inf':return z.all_coeffs() # highest degree first
  c=[Q.zero]*(z.degree()+1)
  for (k,),co in z.terms():
   for l in range(k+1):c[l]+=Q.from_sympy(co)*comb(k,l)*a**(k-l)
  return c
 for i in range(M.rows):
  for j in range(M.cols):
   v=M[i,j]
   if not v:continue
   n,d=map(lambda b:s.Poly(b,h,domain=Q),s.fraction(v))
   u,b=expand(n,0),expand(d,0)
   if a=='inf':u=[-Q.from_sympy(z) for z in u];b=[Q.from_sympy(z) for z in b];p0=d.degree()-n.degree()-2;U=V=0
   else:
    U=next(i for i,v in enumerate(u) if v);V=next(i for i,v in enumerate(b) if v);p0=U-V
   assert p0>=lo
   z=[]
   for k in range(max(0,hi-p0+1)):
    z.append(((u[U+k] if U+k<len(u) else Q.zero)-sum(b[V+l]*z[k-l] for l in range(1,min(k+1,len(b)-V))))/b[V])
   for j0,z0 in enumerate(z):out[p0+j0][i,j]=Q.to_sympy(z0)
 return out

R=Q.poly_ring(p);pp=R.gens[0]
import numpy as np
def pivint(A,prime):
 A=A.copy();m,n=A.shape;rr=list(range(m));cols=[];r=0
 for j in range(n):
  nz=np.flatnonzero(A[r:,j])
  if not len(nz):continue
  w=r+nz[0];A[[r,w]]=A[[w,r]];rr[r],rr[w]=rr[w],rr[r]
  v=A[r]*pow(int(A[r,j]),-1,prime)%prime;A[r]=v
  I=np.array([i for i in range(m) if i!=r])
  A[I]=(A[I]-A[I,j,None]*v)%prime
  cols.append(j);r+=1
 return A,rr[:r],cols
def test(a,r,Ls):
 print('at',a,'r',r,flush=True)
 J=jet(M,a,-r,max(Ls)-r)
 B={k:DomainMatrix.from_Matrix(v).convert_to(R).to_dok() for k,v in J.items()}
 n=M.rows
 for ell in Ls:
  m=n*(ell+1);data={}
  for j in range(ell+1):
   for l in range(j+1):
    for (i,b),c in B[l-r].items():data[(n*j+i,n*(j-l)+b)]=-c
   if j>=r-1:
    k=j-r+1
    for i in range(n):
     idx=(n*j+i,n*k+i);data[idx]=data.get(idx,R.zero)+pp+k
  H=DomainMatrix.from_dok(data,(m,m),R)
  good=False
  for prime in [65521,65519,65497]:
   val=7
   try:
    A=np.zeros((m,m),dtype=np.int64)
    for (i,j),w in data.items():
     A[i,j]=sum(int(c.numerator)*pow(int(c.denominator),-1,prime)*pow(val,t[0],prime) for t,c in w.items())%prime
   except ValueError:continue
   Z,rows,piv=pivint(A,prime)
   if piv[:n]!=list(range(n)) or np.any(Z[:n,n:]):continue
   good=True;break
  print('try',ell,'selected',good,'rank',len(piv),flush=True)
  if not good:continue
  W=H.extract(rows,piv).transpose()
  rr=len(piv)
  Id=DomainMatrix.from_dok({(i,i):R.one for i in range(n)},(rr,n),R)
  U,d=W.solve_den(Id,method='rref')
  E=DomainMatrix.from_dok({(i,i):R.one for i in range(n)},(n,m),R)
  if U.transpose().matmul(H.extract(rows,list(range(m))))!=E*d:
   print('candidate failed generic identity',flush=True);continue
  print('FAST CERTIFICATE',a,ell,s.factor(d.as_expr()),flush=True)
  return
a=sys.argv[2];a=a if a=='inf' else int(a)
r=int(max(s.degree(s.numer(t),h)-s.degree(s.denom(t),h)+2 for t in M if t)) if a=='inf' else (2 if a==0 else 3)
test(a,r,range(2,14))

