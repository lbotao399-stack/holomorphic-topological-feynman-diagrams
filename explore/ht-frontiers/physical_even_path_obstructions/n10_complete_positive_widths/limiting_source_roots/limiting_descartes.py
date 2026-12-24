#!/usr/bin/env python3
"""Standalone rational Descartes + strictly isolated limiting positive roots."""
from fractions import Fraction as F
from math import prod
from pathlib import Path
import argparse,json,hashlib
p=argparse.ArgumentParser()
p.add_argument('--receipts',default='receipts')
args=p.parse_args()
d=Path(args.receipts)
def pin(name,sha):
 a=(d/name).read_bytes();assert hashlib.sha256(a).hexdigest()==sha
 return json.loads(a)
C0=pin('leading_k0_receipt.json','3ff1a71c6cf02cabbe0e7a619c155ef5d77d0d3acb77aaf55047f53d6a77e4f1')
C5=pin('leading_k5_receipt.json','c6f8337fbd82ec5af9ff499fd1d0de2a4fa7010de0959583eafd6dc50bd2f900')
F6=pin('formal_source6_receipt.json','a7e811efd5a5bf7474f66bd52122a3318b34d2dd096636134389b6ad96d7f627')
T=pin('pure_lambda_small_certificate.json','d0aeec9962aa9aefecd6b393fcf5f53d1220a6811a951afbead01aca69a4f50a')
A=pin('limiting_k14_receipt.json','af6a629f44651a55efd4b13da872edffa2452aa4c9e9047ee9dbb802f195f3a4')
Aenv=pin('k14_source_envelopes.json','d67da16b6ef618ce04751067d2a6dccf88f45ced86106683168a63f038f2102f')
N=pin('newton7_refined_fixed_xi1000.json','b82c85df365e08a8d1d3d5d4565a4e27c62477d0af5ca598fd9d1827f928c3ad')
assert A['physicalLimitingSourcePowers']==[1,2,3,4]
u=F(1,1<<53);M=F(4096)*u/(1-F(4096)*u)*6**4
for R,L,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
 e=(rho+1/rho-2)/4;eta=(1-e*(R-1))/(1+e*(R-1)+2*e)
 M+=F(8,3)*L*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
def interval(center,cap):
 x=F(center);e=M*F(*map(int,cap))+F(1,10**100);return x-e,x+e
def scalar(q):
 z=interval(q['center'],q['envelope_cap'])
 assert z==tuple(map(F,q['coefficient_interval']))
 return z
MID=[interval(x,z['upper']) for x,z in zip(A['centers'],Aenv,strict=True)]
assert MID==[tuple(map(F,x)) for x in A['coefficient_intervals']]
D1=F(prod(range(5,18,2)),2**7)
F0=scalar(F6)
F1=tuple(D1*x for x in interval(T['ordered_center_dyadics'][6],T['ordered_envelope_caps'][6]))
CO=[scalar(C0)]+MID+[scalar(C5),(F1[0]-F0[1],F1[1]-F0[0]),tuple(D1*x for x in interval(T['ordered_center_dyadics'][7],T['ordered_envelope_caps'][7]))]
C=[tuple(x/1000**k for x in z) for k,z in enumerate(CO)]
assert C[0][1]<0 and all(x>0 for x,y in C[1:7]) and C[7][1]<0
def V(z):return tuple(sum(x[j]*z**k for k,x in enumerate(C)) for j in (0,1))
U=[V(F(3,1000)),V(F(3,500)),V(F(18,5)),V(F(39,10))]
assert U[0][1]<0<U[1][0] and U[3][1]<0<U[2][0]
assert V(F(1))[0]>0
# Independent fixed-source leading r coefficient must be contained.
center=F(N['center']);Err=sum(map(F,N['analytic']))+F(N['arithmetic'])
assert (center-Err,center+Err)==(F(N['lower']),F(N['upper']))
ind=(-(center+Err)/5040,-(center-Err)/5040)
assert V(F(1))[0]<ind[0]<=ind[1]<V(F(1))[1]
print('Exact source coefficient signs (ascending): -++++++-')
print('Exactly two simple positive roots; strict raw-z brackets (3/1000,3/500), (18/5,39/10)')
for x,ans in zip([F(3,1000),F(3,500),F(18,5),F(39,10)],U,strict=True):
 print(x,*[f'{float(v):.12g}' for v in ans])
print('Independent fixed-source Newton R∞(1) positive and inside direct coefficient enclosure')
print('Global eventual positive-g boundary thresholds tend to inverse high/root (>10/39,<5/18) and inverse low/root (>500/3,<1000/3)')


# Verify the exact scaled outward coefficient input to the independent contour replay.
box=json.loads((d.parent/'limiting_positive_roots_receipt.json').read_bytes())
L=2**180
expected=[[str(F((a*10**28*L).__floor__(),L)),str(F((b*10**28*L).__ceil__(),L))] for a,b in C]
assert box['interval_coefficients']==expected
print('Exact source receipts also reproduce the outward raw-z contour coefficient box.')
