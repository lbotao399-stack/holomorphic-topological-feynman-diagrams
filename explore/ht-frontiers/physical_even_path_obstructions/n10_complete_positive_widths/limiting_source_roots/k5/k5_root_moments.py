#!/usr/bin/env python3
"""Three leading coefficients: exact intervals, centroid and algebraic second central moment."""
from fractions import Fraction as F
from pathlib import Path
from math import prod
import argparse,json
p=argparse.ArgumentParser()
p.add_argument('--pure-r1',required=True)
p.add_argument('--s6-formal',required=True)
p.add_argument('--k5',default='leading_k5_receipt.json')
a=p.parse_args()
D=json.loads(Path(a.pure_r1).read_bytes()); O=json.loads(Path(a.s6_formal).read_bytes()); K=json.loads(Path(a.k5).read_bytes())
u=F(1,1<<53); MM=F(4096)*u/(1-F(4096)*u)*6**4
for R,L,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
    e=(rho+1/rho-2)/4; eta=(1-e*(R-1))/(1+e*(R+1))
    MM+=F(8,3)*L*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
def iv(d,c):
 x=F(d); e=MM*F(*map(int,c))+F(1,10**100);return x-e,x+e
def mul(x,y):
 z=[a*b for a in x for b in y];return min(z),max(z)
def div(x,y):
 assert y[0]*y[1]>0
 return mul(x,(1/y[1],1/y[0]))
D1=F(prod(range(5,18,2)),2**7)
S0=iv(O['center'],O['envelope_cap'])
assert S0==tuple(map(F,O['coefficient_interval']))
S1=tuple(D1*x for x in iv(D['ordered_center_dyadics'][6],D['ordered_envelope_caps'][6]))
E7=tuple(D1*x for x in iv(D['ordered_center_dyadics'][7],D['ordered_envelope_caps'][7]))
E6=S1[0]-S0[1],S1[1]-S0[0]
E5=iv(K['center'],K['envelope_cap'])
assert E5==tuple(map(F,K['coefficient_interval']))
assert E7[1]<0<E6[0]
r6=div(E6,E7);r5=div(E5,E7)
mean=tuple(-F(1000,7)*x for x in r6[::-1])
w=[F(6,49)*r6[1]**2-F(2,7)*r5[1],F(6,49)*r6[0]**2-F(2,7)*r5[0]]
mean2=[10**6*v for v in w]
for s,z in [('a7',E7),('a6',E6),('a5',E5),('all-seven algebraic raw centroid',mean),('algebraic raw central second moment',mean2)]:
 print(s,*[f'{float(x):.13g}' for x in z])
if mean2[1]<0:print('LIMITING SOURCE POLYNOMIAL HAS A NONREAL CONJUGATE PAIR')
elif mean2[0]>0:print('positive second algebraic moment alone gives no reality count')
else:print('central moment sign unresolved')

