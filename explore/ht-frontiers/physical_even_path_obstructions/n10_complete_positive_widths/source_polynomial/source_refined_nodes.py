#!/usr/bin/env python3
"""Exact Gaussian nodes/weights rounded to verified positive binary64 for Jacobi weight sqrt(1-u)."""
from fractions import Fraction as F
from math import comb,lcm
import json,hashlib,argparse
import mpmath as mp
from scipy.special import roots_jacobi
ORDERS=[86,91,102]
BITS=400
N=1<<BITS
S=1<<160
UMAX=F(1,1<<52)
mp.mp.dps=175
def polys(n):
    ans=[]
    for j in range(n+1):
        t=F((-1)**j)
        a=[t]
        for k in range(1,j+1):
            t *= F((j-k+1)*(-(2*j+2*k+1)),2*k*k)
            a.append(t)
        d=lcm(*(q.denominator for q in a))
        b=[int(t*d) for t in a]
        derivative=sum(i*abs(x) for i,x in enumerate(b))
        ans.append((b,d,derivative))
    return ans
DS=[N**k for k in range(max(ORDERS)+1)]
def value(c,x):
    p,d,_=c
    j=len(p)-1
    a=p[-1]
    for k in range(1,j+1): a=a*x+p[j-k]*DS[k]
    return a,d*DS[j]
def rounded_strict(a,b):
    assert 0<a<=b
    ff=float((a+b)/2)
    q=F(ff)
    assert b*(1-UMAX)<=q<=a*(1+UMAX), (a,b,q)
    return ff
def gauss(n):
    p=polys(n)
    candidates=roots_jacobi(n,.5,0)[0]
    data=[]; prev=0
    for k,t in enumerate(candidates):
        a0=(mp.mpf(float(t))+1)/2
        fun=lambda x:mp.jacobi(n,mp.mpf('0.5'),0,2*x-1)
        rr=mp.findroot(fun,(a0-mp.mpf('1e-9'),a0+mp.mpf('1e-9')),tol=mp.mpf('1e-165'),verify=False)
        q=int(mp.floor(rr*N)); l=q-1; r=q+2
        assert prev<l<r<N
        a=value(p[-1],l)[0]; b=value(p[-1],r)[0]
        assert a*b<0, (n,k,'root sign')
        prev=r
        B0=B1=0
        for j,poly in enumerate(p[:-1]):
            v,d=value(poly,q); den=poly[1]
            # Root interval width about q gives |u-u_center| <= 2/N.
            e=(2 * S * poly[2]+N*den-1)//(N*den)
            f=(v*S)//d-e; g=-((-v*S)//d)+e
            xsmin=min(f*f,g*g) if f*g>0 else 0
            xsmax=max(f*f,g*g)
            B0+=(4*j+3)*xsmin;B1+=(4*j+3)*xsmax
        a,b=F(2*S*S,B1),F(2*S*S,B0)
        L,H=F(l,N),F(r,N)
        data.append({"u":rounded_strict(L,H),"v":rounded_strict(1-H,1-L),"w":rounded_strict(a,b),
                     "lo":str(l),"hi":str(r),"wl":[str(a.numerator),str(a.denominator)],"wh":[str(b.numerator),str(b.denominator)]})
    assert len(data)==n
    return data
if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--output',default='refined_jacobi_nodes.json');args=parser.parse_args()
    out={}
    for n in ORDERS:
        out[n]=gauss(n)
        print('certified exact nodes/weights',n,flush=True)
    s=json.dumps(out,separators=(',',':'))
    path=args.output
    open(path,'w').write(s)
    print(path,len(s),hashlib.sha256(s.encode()).hexdigest(),flush=True)

