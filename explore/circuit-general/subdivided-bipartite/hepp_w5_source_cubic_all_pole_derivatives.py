"""All positive-pole derivatives from the already-packed cubic W5 archive."""
from fractions import Fraction as F
from math import comb,factorial,lcm,prod
import numpy as np
from hepp_w5_source_cubic_physical_runner import integer_transport
def next_at_positive(st,coef,z,chunk=12000):
 """Exact next principal coefficient at x=z/2 (z=1,...,14)."""
 assert z in range(1,15)
 ellmax=4 if z%2 else 5
 M=np.empty((8,29,3),dtype=object);M.fill(F(0));Sc=1
 for k in range(8):
  for c in range(-14+k,15-k):
   U=[c-k+2*j for j in range(k+1) if c-k+2*j]
   V=[c+k-2*j-z for j in range(k+1) if c+k-2*j-z]
   q=F(1,prod(U+V))
   hr=sum(F(1,t) for t in V);ha=sum(F(1,t) for t in U+V)
   m=(q,q*hr,q*ha)
   for j,w in enumerate(m):M[k,c+14,j]=w;Sc=lcm(Sc,w.denominator)
 for i in np.ndindex(M.shape):M[i]=int(M[i]*Sc)
 lam=F(15,2);x=F(z,2)
 loga=1/x+sum(1/(x+j-lam) for j in range(1,15) if x+j-lam)
 def coeff(p,r):
  ell=p+r-1
  f=F((-1)**(p-1)*comb(p+r-2,p-1),(-2)**ell)
  if ell==ellmax-1:return f,F(0),F(0)
  g=F((-1)**(p-2)*comb(p+r-3,p-2),(-2)**(ell-1))
  return f*loga,2*f,-g
 mc={(p,r):coeff(p,r) for p in range(1,4) for r in range(1,4) if p+r-1 in (ellmax-1,ellmax)}
 S=lcm(*(w.denominator for v in mc.values() for w in v))
 MM={i:tuple(int(w*S) for w in v) for i,v in mc.items()}
 tot=0;cnt=0
 for lo in range(0,len(st),chunk):
  K,Delta,W=integer_transport(st[lo:lo+chunk],coef[lo:lo+chunk])
  for t in range(-14,15):
   C=t-Delta;R=C-z
   p=np.sum((np.abs(C)<=K)&(((C+K)%2)==0),axis=1)
   r=np.sum((np.abs(R)<=K)&(((R+K)%2)==0),axis=1)
   for pr,m in MM.items():
    keep=(p==pr[0])&(r==pr[1])
    if not np.any(keep):continue
    kk=K[keep];cc=C[keep];w=W[keep]
    assert np.all(np.abs(cc)<=14-kk)
    B=M[kk,cc+14]
    B0=B[:,0,0];B1=B[:,0,1];B2=B[:,0,2]
    for j in range(1,5):
     B1=B1*B[:,j,0]+B0*B[:,j,1]
     B2=B2*B[:,j,0]+B0*B[:,j,2]
     B0=B0*B[:,j,0]
    tot+=sum(w*(m[0]*B0+m[1]*B1+m[2]*B2))
    cnt+=len(B0)
 s0=480*prod(range(1,16,2))**5
 A=lam**4*x*prod(x+j-lam for j in range(1,15) if x+j-lam)/factorial(14)
 return tot*A*F(prod(range(1,14,2))**5,S*s0*Sc**5),cnt


POWERS={0:2}|{z*z:3 if z%2 else 5 for z in range(1,15)}
D0=480*prod(range(1,16,2))**5*2**14*factorial(14)
def derivative_at_positive(y,top_value,next0):
 z=int(y**0.5);assert z*z==y and z>0
 m=POWERS[y];s=4*z
 Drest=prod((y-r)**k for r,k in POWERS.items() if r!=y)
 Dlog=sum(F(k,y-r) for r,k in POWERS.items() if r!=y)
 top=F(top_value,D0*Drest*s**m)
 out=D0*Drest*s**(m-1)*(next0+F(m,z)*top)+Dlog*top_value
 assert out.denominator==1
 return int(out)


def origin_next(st,coef,chunk=12000):
 """Exact Laurent x^-2 at origin; rails coincide by pairs at x=0."""
 M=np.empty((8,29,4),dtype=object);M.fill(F(0));Sc=1
 for k in range(8):
  for c in range(-14+k,15-k):
   U=[c-k+2*j for j in range(k+1) if c-k+2*j]
   q=F(1,prod(U)**2)
   H1=sum(F(1,d) for d in U);H2=sum(F(1,d*d) for d in U)
   for j,y in enumerate((q,q*H1,q*H1**2,q*H2)):
    M[k,c+14,j]=y;Sc=lcm(Sc,y.denominator)
 for i in np.ndindex(M.shape):M[i]=int(M[i]*Sc)
 lam=F(15,2);mu=-sum(F(1,1)/(F(j,2)**2) for j in range(1,14,2))
 CM=(F(1,4),F(1,8),-3*mu/16)
 S=lcm(*(v.denominator for v in CM))
 V=tuple(int(S*z) for z in CM)
 tot=0;cnt=0
 for lo in range(0,len(st),chunk):
  K,D,W=integer_transport(st[lo:lo+chunk],coef[lo:lo+chunk])
  for t in range(-14,15):
   C=t-D;P=np.sum((np.abs(C)<=K)&((C+K)%2==0),axis=1)
   for p in (2,3):
    keep=P==p
    if not np.any(keep):continue
    k=K[keep];c=C[keep];w=W[keep]
    assert np.all(np.abs(c)<=14-k)
    E=M[k,c+14]
    A0=E[:,0,0];A1=E[:,0,1];A2=E[:,0,2];B2=E[:,0,3]
    for j in range(1,5):
     if p==3:
      A2=A2*E[:,j,0]+2*A1*E[:,j,1]+A0*E[:,j,2]
      A1=A1*E[:,j,0]+A0*E[:,j,1]
      B2=B2*E[:,j,0]+A0*E[:,j,3]
     A0=A0*E[:,j,0]
    rr=V[0]*A0 if p==2 else V[1]*(A2-B2)+V[2]*A0
    tot+=sum(w*rr);cnt+=len(w)
 s0=480*prod(range(1,16,2))**5
 A=lam**4*prod(j-lam for j in range(1,15))/factorial(14)
 return tot*A*F(prod(range(1,14,2))**5,S*s0*Sc**5),cnt

def origin_numerator_derivative(P0,next0):
 Drest=prod((-r)**m for r,m in POWERS.items() if r)
 Dlog=sum(F(m,-r) for r,m in POWERS.items() if r)
 V=D0*Drest*4*next0+Dlog*P0
 assert V.denominator==1
 return int(V)

def from_archive(state_file,node_file,requested):
 import hashlib,json
 from pathlib import Path
 with open(state_file,"rb") as h:sha=hashlib.file_digest(h,"sha256").hexdigest()
 with np.load(state_file,allow_pickle=False) as a:
  assert str(a['source_tag'])=='cubic-S-plus-tA-source-20261221'
  st=a['states'];co=a['coef']
 assert st.dtype==np.uint8 and co.dtype==np.int64 and len(st)==len(co)
 print("loaded exact cubic state archive",len(st),sha,flush=True)
 raw=Path(node_file).read_text()
 if not raw.lstrip().startswith("{"):
  raw=next(s.split(" ",1)[1] for s in raw.splitlines() if s.startswith("CUBIC_PHYSICAL_POLE_NODE_JSON "))
 nodes={int(k):int(v) for k,v in json.loads(raw).items()}
 assert set(nodes)==set(POWERS)
 out={}
 for z in requested:
  if z==0:
   n,cnt=origin_next(st,co)
   out[0]=origin_numerator_derivative(nodes[0],n)
  else:
   n,cnt=next_at_positive(st,co,z)
   out[z*z]=derivative_at_positive(z*z,nodes[z*z],n)
  print("CUBIC_PHYSICAL_NEXT_PRINCIPAL_AND_DERIVATIVE",z,str(n),cnt,str(out[z*z]),flush=True)
 print("CUBIC_PHYSICAL_NUMERATOR_POSITIVE_DERIVATIVES_JSON",json.dumps({str(y):str(v) for y,v in out.items()}),flush=True)

if __name__=="__main__":
 import sys
 from_archive(sys.argv[1],sys.argv[2], tuple(map(int,sys.argv[3:])) or tuple(range(15)))
