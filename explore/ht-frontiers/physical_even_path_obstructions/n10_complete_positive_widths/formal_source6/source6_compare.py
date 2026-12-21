#!/usr/bin/env python3
"""Exact interval comparison for next all-even leading source coefficient."""
from fractions import Fraction as F
from pathlib import Path
from math import prod
import hashlib,json,argparse
p=argparse.ArgumentParser()
p.add_argument('--pure-r1',default='pure_lambda_small_certificate.json')
p.add_argument('--formal',default='formal_source6_receipt.json')
a=p.parse_args()
R=json.loads(Path(a.pure_r1).read_bytes())
raw=Path(a.formal).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='a7e811efd5a5bf7474f66bd52122a3318b34d2dd096636134389b6ad96d7f627'
O=json.loads(raw); assert O['pure_source_units']=='t=xi/1000'
u=F(1,1<<53); M=F(4096)*u/(1-F(4096)*u)*6**4
for Rr,L,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
    e=(rho+1/rho-2)/4;eta=(1-e*(Rr-1))/(1+e*(Rr+1))
    M+=F(8,3)*L*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
def interval(d,c):
    d=F(d);e=M*F(*map(int,c))+F(1,10**100);return d-e,d+e
D1=F(prod(range(5,18,2)),2**7)
S0=interval(O['center'],O['envelope_cap'])
assert S0==tuple(map(F,O['coefficient_interval']))
S1=tuple(D1*v for v in interval(R['ordered_center_dyadics'][6],R['ordered_envelope_caps'][6]))
ell=tuple(D1*v for v in interval(R['ordered_center_dyadics'][7],R['ordered_envelope_caps'][7]))
s=(S1[0]-S0[1],S1[1]-S0[0])
assert ell[1]<0<s[0]
z=(1000*s[0]/(-7*ell[0]),1000*s[1]/(-7*ell[1]))
assert F(5133,10000)<z[0] and z[1]<F(5442,10000)
for n,w in [('S6^(t)(0)',S0),('S6^(t)(1)',S1),('limiting degree-six scaled coefficient',s),('raw-z pure root centroid',z)]:
    print(n,*(f'{float(x):.14g}' for x in w))
print('RAW-LIMITING-MASTER NEXT COEFFICIENT POSITIVE')

