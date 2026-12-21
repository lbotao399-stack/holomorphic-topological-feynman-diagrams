#!/usr/bin/env python3
"""Actual four-old-axis tensor Gauss-Jacobi contraction and exact error summation."""
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
from math import comb,prod
import json,hashlib,argparse
import numpy as np
from pathlib import Path
parser=argparse.ArgumentParser()
parser.add_argument('--compact',default='compact_controls.json')
parser.add_argument('--nodes',default='jacobi_nodes.json')
parser.add_argument('--receipt',default='gauss_receipt.json')
parser.add_argument('--no-write',action='store_true')
args=parser.parse_args()
def pin(name,sha):
    raw=Path(name).read_bytes(); assert hashlib.sha256(raw).hexdigest()==sha
    return json.loads(raw)
Q=pin(args.compact,'a5580eacd5f69c5252fc8b561deb796687f25faa45dae49cfa0eee469bc2abb0')
nodes=pin(args.nodes,'f4a0d14cbc0d8afc69901518c329405ca1548379effb87e3b73e8bf11576b4cb')
Ls=[45,39,39,29]; ns=[74,79,79,90]; ratios=[23,27,27,35]
rhos=[F(4,3),F(21,16),F(21,16),F(51,40)]
u0=F(1,1<<53)
rel=2*u0
C=F(2374,10**11)
a0,d0,scale=map(lambda k:int(Q[k]),('a0','d0','scale'))
aa=[int(t) for t in Q['A0']]
dd=[int(t) for t in Q['D1']]
bound=F(4096)*u0/(1-F(4096)*u0)*C*6**4+F(1,10**100)
def indices(i,n):
    return [(i//n**(3-k))%n for k in range(4)]
def disp(i,n):
    return prod(F(L,9)**k for L,k in zip(Ls,indices(i,n)))
def cfloat(target):
    v=float(target)
    assert abs(F(v)-target)<=rel*abs(target)
    return v
def nfloat(R):
    with localcontext() as ctx:
        ctx.prec=90
        f=float(D(R.numerator)/D(R.denominator)/D(a0).sqrt())
    assert f*R>0
    z=F(f)*F(f)*a0/(R*R)
    assert (1-rel)**2<=z<=(1+rel)**2
    return f
for a,t0 in [(aa,a0),(dd,d0)]:
    c=[F(z,t0)*disp(i,2) for i,z in enumerate(a)]
    assert min(c)>=1 and max(c)<10**5
    for j,R in enumerate(ratios):
        mask=1<<(3-j)
        for i in range(16):
            if i&mask: continue
            r=c[i|mask]/c[i]
            assert F(1,R)<r<R
A=np.asarray([cfloat(F(x,a0)*disp(i,2)) for i,x in enumerate(aa)]).reshape((2,)*4)
T=np.asarray([cfloat(F(x,d0)*disp(i,2)) for i,x in enumerate(dd)]).reshape((2,)*4)
P0=prod(Ls)
P=np.asarray([nfloat(F(int(x,36)*P0,scale*a0**8*d0**7)*disp(i,14)) for i,x in enumerate(Q['P'])]).reshape((14,)*4)
assert np.max(np.abs(P))<1e90
bc=[]; lin=[]; ww=[]
for n in ns:
    rows=nodes[str(n)]
    assert len(rows)==n
    u=np.asarray([r['u'] for r in rows]);v=np.asarray([r['v'] for r in rows]);w=np.asarray([r['w'] for r in rows])
    assert min(u)>1e-6 and min(v)>1e-6 and min(w)>1e-8
    up=[np.ones(n)];vp=[np.ones(n)]
    for i in range(13):
        up.append(up[-1]*u);vp.append(vp[-1]*v)
    B=np.stack([(up[i]*vp[13-i])*float(comb(13,i)) for i in range(14)],axis=1)
    bc.append(B);lin.append(np.stack([v,u],axis=1));ww.append(w)
def axis(a,B,j):
    a=np.moveaxis(a,j,0)
    l=len(a)
    out=np.zeros((len(B),)+a.shape[1:],dtype=np.float64)
    ext=(len(B),)+(1,)*(a.ndim-1)
    for k in range(l):
        out += B[:,k].reshape(ext)*a[k]
    return np.moveaxis(out,0,j)
for j in [3,2,1]:
    P=axis(P,bc[j],j); A=axis(A,lin[j],j);T=axis(T,lin[j],j)
Xparts=[]
for b in range(0,ns[0],4):
    Pb=axis(P,bc[0][b:b+4],0);a=axis(A,lin[0][b:b+4],0);d=axis(T,lin[0][b:b+4],0)
    assert np.min(a)>0.999 and np.min(d)>0.999 and np.max(a)<10**5 and np.max(d)<10**5
    a2=a*a;a4=a2*a2;a8=a4*a4
    d2=d*d;d4=d2*d2
    root=np.sqrt(a)
    sq=root*root
    assert np.all(sq>=a*(1.0-2.0**-50)) and np.all(sq<=a*(1.0+2.0**-50))
    E=Pb/((a8*root)*((d4*d2)*d))
    for j in [3,2,1]:
        E=axis(E,ww[j].reshape(1,-1),j)
    Xparts.extend(E.ravel())
Xparts=np.asarray(Xparts,dtype=np.float64)
assert len(Xparts)==ns[0]
S0=float(axis(Xparts,ww[0].reshape(1,-1),0)[0])
e=[]
for R,L,rho,n in zip(ratios,Ls,rhos,ns):
    ee=(rho+1/rho-2)/4
    eta=(1-ee*(R-1))/(1+ee*(R+1))
    assert 0<eta<1
    e.append(F(8,3)*C*L*216*eta**(-16)*rho**(1-2*n)/(rho-1))
exact=F(S0)
err=bound+sum(e)
lower,upper=exact-err,exact+err
assert upper<0
print('tensor binary64',S0,'exact dyadic',exact)
print('one-axis analytic errors:', [float(x) for x in e],'rounding',float(bound))
print('certified interval approximate',float(lower),float(upper))
print('LOWER',lower)
print('UPPER',upper)
out={'tensor':str(exact),'analytic_errors':[str(x) for x in e],'rounding':str(bound),'lower':str(lower),'upper':str(upper)}
s=json.dumps(out,separators=(',',':'))
if not args.no_write: Path(args.receipt).write_text(s)
print('receipt',len(s),hashlib.sha256(s.encode()).hexdigest())
