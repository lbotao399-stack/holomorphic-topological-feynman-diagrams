#!/usr/bin/env python3
"""Directed tensor Gauss-Jacobi for one exact definite Newton coefficient."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
from math import comb,prod
import hashlib,json,sys,numpy as np
home=Path(__file__).resolve().parent/'work'
k=int(sys.argv[1]); nodesfile=Path(sys.argv[2]) if len(sys.argv)>2 else home/'nodes.json'
ns=list(map(int,sys.argv[3].split(','))) if len(sys.argv)>3 else [74,79,79,90]
if len(ns)!=4 or max(ns)>160 or min(ns)<2:raise ValueError('n choices')
un=1<<53;u0=F(1,un);rel=2*u0
raw=(home/f'newton{k}.json').read_bytes(); P0=json.loads(raw);digs=hashlib.sha256(raw).hexdigest()
env=json.loads((home/f'newton{k}.json.envelope.json').read_bytes())
assert env['inputSHA']==digs and env['k']==P0['k']==k and P0['degree']==16 and P0['fixedXi']==1000
aa=list(map(int,P0['determinantRawA']));dd=list(map(int,P0['determinantRawD']))
a0,d0=aa[0],dd[0];scl=int(P0['scale']);assert scl==232243200
C=F(*map(int,env['C']))
Ls=[45,39,39,29];rs=[23,27,27,35]
rhos=[F(4,3),F(21,16),F(21,16),F(51,40)]
nd=16; side=nd+1
def idx(i,n):return [(i//n**(3-k))%n for k in range(4)]
def cfloat(f):
 v=float(f);assert abs(F(v)-f)<=rel*abs(f)
 return v
def pfloat(q):
 if q==0:return 0.0
 with localcontext() as context:
  context.prec=95
  v=float(D(q.numerator)/D(q.denominator)/D(a0).sqrt())
 assert v*q>0 and (1-rel)**2<=F(v)**2*a0/q**2<=(1+rel)**2
 return v
def coeffA(aa,a0):
 T=[F(x,a0)*prod(L**j for j,L in zip(idx(i,2),Ls)) for i,x in enumerate(aa)]
 assert min(T)>=1 and max(T)<10**5
 for j,R in enumerate(rs):
  b=1<<(3-j)
  assert all(F(1,R)<T[i|b]/T[i]<R for i in range(16) if not i&b)
 return np.asarray([cfloat(v) for v in T]).reshape((2,)*4)
A=coeffA(aa,a0); B=coeffA(dd,d0)
def ratP(i,x):
 js=idx(i,side)
 v=F(int(x,36)*prod(Ls),scl*a0**11*d0**7)
 for L,j in zip(Ls,js):v*=F(L**j,comb(nd,j))
 return v
P=np.asarray([pfloat(ratP(i,x)) for i,x in enumerate(P0['P'])]).reshape((17,)*4)
assert np.max(np.abs(P))<10.**100 and np.all(np.isfinite(P))
nr=nodesfile.read_bytes();node_sha=hashlib.sha256(nr).hexdigest()
if nodesfile.name=='ht_n10_signed_global_jacobi_nodes_20261221.json':
 assert node_sha=='f4a0d14cbc0d8afc69901518c329405ca1548379effb87e3b73e8bf11576b4cb'
else:
 assert node_sha==nodesfile.with_suffix(nodesfile.suffix+'.sha256').read_text().strip()
G=json.loads(nr);bs=[];ls=[];ws=[]
for n in ns:
 rows=G[str(n)];assert len(rows)==n
 u=np.asarray([r['u'] for r in rows]);v=np.asarray([r['v'] for r in rows]);w=np.asarray([r['w'] for r in rows])
 assert min(u)>1e-7 and min(v)>1e-7 and min(w)>1e-8
 powu=[np.ones(n)];powv=[np.ones(n)]
 for j in range(nd):powu.append(powu[-1]*u);powv.append(powv[-1]*v)
 bs.append(np.stack([(powu[i]*powv[nd-i])*float(comb(nd,i)) for i in range(side)],axis=1))
 ls.append(np.stack([v,u],axis=1));ws.append(w)
def axis(t,q,j):
 t=np.moveaxis(t,j,0);r=np.zeros((len(q),)+t.shape[1:],dtype=np.float64)
 ext=(len(q),)+(1,)*(t.ndim-1)
 for z in range(len(t)):r+=q[:,z].reshape(ext)*t[z]
 return np.moveaxis(r,0,j)
for j in (3,2,1):
 P=axis(P,bs[j],j);A=axis(A,ls[j],j);B=axis(B,ls[j],j)
xs=[]
for j in range(0,ns[0],4):
 a=axis(A,ls[0][j:j+4],0);b=axis(B,ls[0][j:j+4],0);v=axis(P,bs[0][j:j+4],0)
 assert min(a.min(),b.min())>.999 and max(a.max(),b.max())<1e5
 t=np.sqrt(a);t2=t*t
 assert np.all(t>0) and np.all(t2>=a*(1.0-2.0**-50)) and np.all(t2<=a*(1.0+2.0**-50))
 a2=a*a;a4=a2*a2;a8=a4*a4;a11=(a8*a2)*a
 b2=b*b;b4=b2*b2;b7=(b4*b2)*b
 z=v/((a11*t)*b7)
 for l in (3,2,1):z=axis(z,ws[l].reshape(1,-1),l)
 xs.extend(z.ravel())
v=F(float(axis(np.asarray(xs),ws[0].reshape(1,-1),0)[0]))
errors=[]
for rho,n,R,L in zip(rhos,ns,rs,Ls):
 e=(rho+1/rho-2)/4;eta=(1-e*(R-1))/(1+e*(R+1))
 assert 0<eta<1
 errors.append(F(8,3)*C*L*216*eta**(-19)*rho**(1-2*n)/(rho-1))
extra=F(4096)*u0/(1-F(4096)*u0)*C*6**4+F(1,10**100)
rad=sum(errors)+extra
out=dict(kind='directed-newton',k=k,tensorSHA=digs,nodeSHA=node_sha,orders=ns,pointlessEnvelope=str(C),center=str(v),analytic=list(map(str,errors)),arithmetic=str(extra),lower=str(v-rad),upper=str(v+rad))
print(json.dumps(dict(k=k,orders=ns,center=float(v),radius=float(rad),lower=float(v-rad),upper=float(v+rad))))
target=home/f'newton{k}.directed.{"-".join(map(str,ns))}.json';target.write_text(json.dumps(out,separators=(',',':')))

