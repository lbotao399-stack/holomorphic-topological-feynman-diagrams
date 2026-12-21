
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
def test(a,r,Ls):
 print('at',a,'r',r,flush=True)
 J=jet(M,a,-r,max(Ls)-r)
 B={k:DomainMatrix.from_Matrix(v).convert_to(K).to_dok() for k,v in J.items()}
 n=M.rows
 for ell in Ls:
  m=n*(ell+1);data={}
  for j in range(ell+1):
   for l in range(j+1):
    for (i,b),c in B[l-r].items():data[(n*j+i,n*(j-l)+b)]=-c
   if j>=r-1:
    k=j-r+1
    for i in range(n):
     idx=(n*j+i,n*k+i);data[idx]=data.get(idx,K.zero)+P+k
  H=DomainMatrix.from_dok(data,(m,m),K)
  V,piv=H.rref()
  rr=len(piv);print(' tried',ell,'rank',rr,flush=True)
  if tuple(piv[:n])!=tuple(range(n)):continue
  # Test whether rows are pure selectors for w0 in the entire coefficient matrix.
  D=V.to_dok()
  if any(i<n and j>=n for (i,j) in D):continue
  _,rowidx=H.transpose().rref()
  W=H.extract(list(rowidx),list(piv)).transpose()
  # The target e0..e10 has its coordinates on the pivot columns equal to first n unit vectors.
  Id=DomainMatrix.from_dok({(i,i):K.one for i in range(n)},(rr,n),K)
  U=W.inv().matmul(Id)
  E=DomainMatrix.from_dok({(i,i):K.one for i in range(n)},(n,m),K)
  assert U.transpose().matmul(H.extract(list(rowidx),list(range(m))))==E
  d=K.field.ring.one
  for a0 in U.to_dok().values():d=d.lcm(a0.denom)
  print('CERTIFICATE',a,ell,s.factor(d.as_expr()),flush=True)
  return
print('start',flush=True)
tests={0:2,-2:3,-3:3,-6:3,'inf':int(max(s.degree(s.numer(t),h)-s.degree(s.denom(t),h)+2 for t in M if t))}
a=sys.argv[2];a=a if a=='inf' else int(a)
test(a,tests[a],range(2,9))

