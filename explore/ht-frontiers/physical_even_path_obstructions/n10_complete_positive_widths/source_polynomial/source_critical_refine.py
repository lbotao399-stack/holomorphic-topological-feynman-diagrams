#!/usr/bin/env python3
"""Refined fixed-source transition bracket from two independent higher-order directed coefficients."""
from fractions import Fraction as F
from pathlib import Path
import argparse,json,hashlib
p=argparse.ArgumentParser()
p.add_argument('--pure',default='pure_lambda_small_certificate.json')
p.add_argument('--refined',default='refined_constant_linear_receipt.json')
args=p.parse_args()
A=json.loads(Path(args.pure).read_text())
raw=Path(args.refined).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='5267730478bccdc5498fae0651eaa33434b1663f6763dd3ed34e32eb07b8efd0'
B=json.loads(raw)
assert B['refined_orders']==[86,91,91,102]
u0=F(1,1<<53)
def mult(ns):
    w=F(4096)*u0/(1-F(4096)*u0)*6**4
    for (R,L,rho),n in zip([(23,45,F(4,3)),(27,39,F(21,16)),(27,39,F(21,16)),(35,29,F(51,40))],ns):
        e=(rho+1/rho-2)/4; eta=(1-e*(R-1))/(1+e*(R+1))
        w+=F(8,3)*L*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
    return w
M=mult([74,79,79,90])
H=mult([86,91,91,102])
C=[]
for k,(d,c) in enumerate(zip(A['ordered_center_dyadics'],A['ordered_envelope_caps'],strict=True)):
    x=F(d);cap=F(*map(int,c));e=M*cap+F(1,10**100)
    z=(x-e,x+e)
    if k<2:
        y=F(B['centers'][k]);f=H*cap+F(1,10**100)
        ez=(y-f,y+f)
        assert ez==tuple(map(F,B['coefficient_intervals'][k]))
        z=max(z[0],ez[0]),min(z[1],ez[1])
        assert z[0]<=z[1]
    C.append(z)
m=[F(2**(k+2)-2,(k+1)*(k+2)) for k in range(8)]
def at(g):
    u=1/(1000*g)
    return tuple(sum(c[j]*m[k]*u**k for k,c in enumerate(C)) for j in (0,1))
L=F(17441,20)
H=F(43691,50)
z,w=at(L),at(H)
assert z[0]>0>w[1]
print('refined gcrit bracket exact',L,H,'decimal',float(L),float(H))
print('strict endpoint margins',float(z[0]),float(w[1]))

