#!/usr/bin/env python3
"""Directed polynomial-valued complete positive signed n10 source period."""
from fractions import Fraction as F
from decimal import Decimal as D,localcontext
from math import comb,prod
import json,hashlib,sys,gzip
import numpy as np
from pathlib import Path
dir=Path(sys.argv[1] if len(sys.argv)>1 else '.')
node_path=Path(sys.argv[2] if len(sys.argv)>2 else 'jacobi_nodes.json')
env=json.loads((dir/'source_envelopes.json').read_bytes())
assert [t['l'] for t in env]==list(range(8))
node_raw=node_path.read_bytes()
assert hashlib.sha256(node_raw).hexdigest()=='f4a0d14cbc0d8afc69901518c329405ca1548379effb87e3b73e8bf11576b4cb'
nodes=json.loads(node_raw)
def load(j):
    raw=gzip.decompress((dir/f'source_compact_{j}.json.gz').read_bytes())
    assert hashlib.sha256(raw).hexdigest()==env[j]['sha']
    p=json.loads(raw); assert p['sourcePower']==j and p['sourceReference']==1000
    return p
Q=load(0)
Ls=[45,39,39,29]; ns=[74,79,79,90]; ratios=[23,27,27,35]
rhos=[F(4,3),F(21,16),F(21,16),F(51,40)]
u0=F(1,1<<53)
rel=2*u0

a0,d0,scale=map(lambda k:int(Q[k]),('a0','d0','scale'))
aa=[int(t) for t in Q['A0']]
dd=[int(t) for t in Q['D1']]

def indices(i,n):
    return [(i//n**(3-k))%n for k in range(4)]
def disp(i,n):
    return prod(F(L,9)**k for L,k in zip(Ls,indices(i,n)))
def cfloat(target):
    v=float(target)
    assert abs(F(v)-target)<=rel*abs(target)
    return v
def nfloat(R):
    if not R: return 0.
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
    A=axis(A,lin[j],j)
    T=axis(T,lin[j],j)
den=[]
for b in range(0,ns[0],4):
    a=axis(A,lin[0][b:b+4],0);d=axis(T,lin[0][b:b+4],0)
    assert np.min(a)>0.999 and np.min(d)>0.999 and np.max(a)<10**5 and np.max(d)<10**5
    a2=a*a;a4=a2*a2;a8=a4*a4
    d2=d*d;d4=d2*d2
    root=np.sqrt(a);sq=root*root
    assert np.all(sq>=a*(1.0-2.0**-50)) and np.all(sq<=a*(1.0+2.0**-50))
    den.append((a8*root)*((d4*d2)*d))
print('denominator tape generated; float error counted uniformly',flush=True)
weights=[F(1,1)]*4
for i,(R,L,rho,n) in enumerate(zip(ratios,Ls,rhos,ns)):
    ee=(rho+1/rho-2)/4
    eta=(1-ee*(R-1))/(1+ee*(R+1))
    weights[i]=F(8,3)*L*216*eta**(-16)*rho**(1-2*n)/(rho-1)
round_scale=F(4096)*u0/(1-F(4096)*u0)*6**4
disp0=[disp(i,14) for i in range(14**4)]
coef=[];s=F(0);center=[]
for power in range(8):
    Qp=load(power)
    assert all(Qp[k]==Q[k] for k in ('scale','a0','d0','A0','D1'))
    P0=prod(Ls)
    P=np.asarray([nfloat(F(int(x,36)*P0,scale*a0**8*d0**7)*disp0[i]) for i,x in enumerate(Qp['P'])]).reshape((14,)*4)
    assert np.max(np.abs(P))<1e90
    for j in [3,2,1]:
        P=axis(P,bc[j],j)
    Xparts=[]
    for q,b in enumerate(range(0,ns[0],4)):
        E=axis(P,bc[0][b:b+4],0)/den[q]
        for j in [3,2,1]:
            E=axis(E,ww[j].reshape(1,-1),j)
        Xparts.extend(E.ravel())
    S0=F(float(axis(np.asarray(Xparts,dtype=np.float64),ww[0].reshape(1,-1),0)[0]))
    C=F(*map(int,env[power]['upper']))
    err=(sum(weights)+round_scale)*C+F(1,10**100)
    coef.append((S0-err,S0+err))
    center.append(S0)
    print('SOURCE COEFF',power,'analytic envelope',float(C),'interval',float(S0-err),float(S0+err),flush=True)
    (dir/'source_polynomial_partial_receipt.json').write_text(json.dumps({
        'coefficient_intervals':[[str(a),str(b)] for a,b in coef],
        'centers':[str(a) for a in center]},separators=(',',':')))
base=F(-7927027852595595,2475880078570760549798248448)
assert sum(a for a,b in coef)<base<sum(b for a,b in coef)
def B_bounds(L,H,i):
    n=7
    C=[]
    for k in range(n+1):
        E=F(0)
        for j in range(min(i,k)+1):
            E+=F(comb(k,j)*comb(i,j),comb(n,j))*L**(k-j)*(H-L)**j
        C.append(E)
    return sum(a*c for (a,b),c in zip(coef,C)),sum(b*c for (a,b),c in zip(coef,C))
boxes=[]
for l,h in [(0,2),(0,1),(F(1,2),F(3,2)),(F(9,10),F(11,10)),(0,10),(1,100),(1,1000)]:
    b=[B_bounds(F(l),F(h),i) for i in range(8)]
    boxes.append((str(l),str(h),[[str(x),str(y)] for x,y in b]))
    print('SOURCE BOX',l,h,'all negative',all(y<0 for x,y in b),'all positive',all(x>0 for x,y in b),flush=True)
out={'source_variable':'t=xi/1000','coefficient_intervals':[[str(a),str(b)] for a,b in coef],
     'centers':[str(a) for a in center],'boxes':boxes}
s=json.dumps(out,separators=(',',':'))
(dir/'source_polynomial_receipt.json').write_text(s)
print('DIRECTED SOURCE POLYNOMIAL receipt',len(s),hashlib.sha256(s.encode()).hexdigest(),flush=True)
