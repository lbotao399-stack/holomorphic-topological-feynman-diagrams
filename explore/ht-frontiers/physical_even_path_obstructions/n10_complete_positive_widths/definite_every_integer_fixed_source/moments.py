#!/usr/bin/env python3
"""One positive Gauss moment tensor, many signed exact Newton coefficients."""
from fractions import Fraction as F
from decimal import Decimal as D, localcontext
from pathlib import Path
from math import comb,prod
import json,hashlib,sys,numpy as np,os
home=Path(__file__).resolve().parent/'work'
old=home/'baseline_compact_controls.json'
nodes=Path(sys.argv[2])
ns=list(map(int,sys.argv[3].split(',')))
assert len(ns)==4 and min(ns)>=2 and max(ns)<=160
mode=sys.argv[1]; L=[45,39,39,29];rho=[F(4,3),F(21,16),F(21,16),F(51,40)];ratios=[23,27,27,35]
deg=16;u=F(1,1<<53);rel=2*u
def sha(v):return hashlib.sha256(v).hexdigest()
def indices(i,s):return [(i//s**(3-k))%s for k in range(4)]
def cfloat(f):
 x=float(f);assert abs(F(x)-f)<=rel*abs(f)
 return x
def pfloat(q,a0):
 if q==0:return 0.0
 with localcontext() as c:
  c.prec=95
  v=float(D(q.numerator)/D(q.denominator)/D(a0).sqrt())
 assert v*q>0 and (1-rel)**2<=F(v)**2*a0/q**2<=(1+rel)**2
 return v
def axis(t,q,j):
 t=np.moveaxis(t,j,0);r=np.zeros((len(q),)+t.shape[1:],dtype=np.float64)
 ext=(len(q),)+(1,)*(t.ndim-1)
 for b in range(len(t)):r+=q[:,b].reshape(ext)*t[b]
 return np.moveaxis(r,0,j)
nskey='-'.join(map(str,ns));dst=home/f'moments-{nskey}.npy'
nr=nodes.read_bytes();nsha=sha(nr)
default='f4a0d14cbc0d8afc69901518c329405ca1548379effb87e3b73e8bf11576b4cb'
if nodes.name=='ht_n10_signed_global_jacobi_nodes_20261221.json':assert nsha==default
else:assert nsha==nodes.with_suffix(nodes.suffix+'.sha256').read_text().strip()
OR=old.read_bytes(); assert sha(OR)=='a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0'
oldJ=json.loads(OR);a0=int(oldJ['a0']);d0=int(oldJ['d0'])
def detgrid(data,anchor):
 co=[F(int(x),anchor)*prod(F(scale,9)**j for scale,j in zip(L,indices(i,2))) for i,x in enumerate(data)]
 assert min(co)>=1 and max(co)<10**5;m=[]
 for j,R in enumerate(ratios):
  bit=1<<(3-j)
  assert all(F(1,R)<co[i|bit]/co[i]<R for i in range(16) if not i&bit)
 return np.asarray([cfloat(x) for x in co]).reshape((2,)*4)
if mode=="build":
 N=json.loads(nr);lin=[];wb=[]
 for n in ns:
  g=N[str(n)];assert len(g)==n
  x=np.asarray([r['u'] for r in g]);y=np.asarray([r['v'] for r in g]);w=np.asarray([r['w'] for r in g])
  assert min(x)>1e-7 and min(y)>1e-7 and min(w)>1e-8
  U=[np.ones(n)];V=[np.ones(n)]
  for j in range(deg):U.append(U[-1]*x);V.append(V[-1]*y)
  B=np.stack([((U[i]*V[deg-i])*float(comb(deg,i)))*w for i in range(deg+1)],axis=0)
  lin.append(np.stack([y,x],axis=1));wb.append(B)
 A=detgrid(oldJ['A0'],a0);B=detgrid(oldJ['D1'],d0)
 for j in (3,2,1):A=axis(A,lin[j],j);B=axis(B,lin[j],j)
 T=np.zeros((17,)*4,dtype=np.float64)
 for j in range(0,ns[0],4):
  a=axis(A,lin[0][j:j+4],0);b=axis(B,lin[0][j:j+4],0)
  assert min(a.min(),b.min())>.999 and max(a.max(),b.max())<10**5
  v=np.sqrt(a);v2=v*v
  assert np.all(v>0) and np.all(v2>=a*(1.0-2.0**-50)) and np.all(v2<=a*(1.0+2.0**-50))
  a2=a*a;a4=a2*a2;a8=a4*a4;a11=(a8*a2)*a
  b2=b*b;b4=b2*b2;b7=(b4*b2)*b
  z=1.0/((a11*v)*b7)
  del a,b,v,v2,a2,a4,a8,a11,b2,b4,b7
  for l in (3,2,1):z=axis(z,wb[l],l)
  T+=axis(z,wb[0][:,j:j+4],0)
 assert np.all(np.isfinite(T)) and np.all(T>0)
 with open(str(dst)+'.partial','wb') as f:np.save(f,T)
 os.replace(str(dst)+'.partial',dst)
 me={'momentSHA':sha(dst.read_bytes()),'nodeSHA':nsha,'orders':ns,'shape':[17]*4,'L':L,'min':float(T.min()),'max':float(T.max())}
 dst.with_suffix('.receipt.json').write_text(json.dumps(me,separators=(',',':')))
 print(json.dumps(me))
elif mode=="eval":
 k=int(sys.argv[4]); r=(home/f'newton{k}.json').read_bytes();P=json.loads(r)
 assert P['degree']==16 and P['k']==k and P['scale']=='232243200'
 E=json.loads((home/f'newton{k}.json.envelope.json').read_bytes())
 assert E['inputSHA']==sha(r);C=F(*map(int,E['C']))
 me=json.loads(dst.with_suffix('.receipt.json').read_bytes())
 assert me['momentSHA']==sha(dst.read_bytes()) and me['nodeSHA']==nsha and me['orders']==ns and me['L']==L
 M=np.load(dst,allow_pickle=False).ravel()
 p=np.asarray([pfloat(F(int(q,36)*prod(L),232243200*a0**11*d0**7)*prod(F(ell**j,comb(16,j)) for ell,j in zip(L,indices(i,17))),a0) for i,q in enumerate(P['P'])],dtype=np.float64)
 assert np.max(np.abs(p))<10.**100 and np.all(np.isfinite(p))
 terms=p*M
 while len(terms)>1:
  n=len(terms)//2
  z=terms[:2*n:2]+terms[1:2*n:2]
  if len(terms)%2:z=np.append(z,terms[-1])
  terms=z
 center=F(float(terms[0]));errors=[]
 for ell,rr,n,R in zip(L,rho,ns,ratios):
  e=(rr+1/rr-2)/4;eta=(1-e*(R-1))/(1+e*(R+1));assert 0<eta<1
  errors.append(F(8,3)*C*ell*216*eta**(-19)*rr**(1-2*n)/(rr-1))
 extra=F(4096)*u/(1-F(4096)*u)*C*6**4+F(1,10**100);rad=sum(errors)+extra
 out=dict(kind='directed-newton',k=k,tensorSHA=sha(r),momentSHA=me['momentSHA'],nodeSHA=nsha,orders=ns,center=str(center),analytic=list(map(str,errors)),arithmetic=str(extra),lower=str(center-rad),upper=str(center+rad))
 dst2=home/f'newton{k}.moments.{nskey}.json';dst2.write_text(json.dumps(out,separators=(',',':')))
 print(json.dumps(dict(k=k,orders=ns,center=float(center),radius=float(rad),lower=float(center-rad),upper=float(center+rad))))
else: raise ValueError('build or eval')

