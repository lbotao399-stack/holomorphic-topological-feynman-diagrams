#!/usr/bin/env python3
"""Rational standalone check of the fixed-source zero and all-positive-g halfline."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import argparse,json
p=argparse.ArgumentParser()
p.add_argument('--certificate',default='source_small_certificate.json')
p.add_argument('--derive-from',help='directory containing source_polynomial_receipt.json and source_envelopes.json')
args=p.parse_args()
if args.derive_from:
    base=Path(args.derive_from)
    P=json.loads((base/'source_polynomial_receipt.json').read_bytes())
    U=json.loads((base/'source_envelopes.json').read_bytes())
    C={'ordered_center_dyadics':P['centers'],'ordered_envelope_caps':[x['upper'] for x in U],
       'ordered_compact_tensor_hashes':[x['sha'] for x in U]}
    Path(args.certificate).write_text(json.dumps(C,separators=(',',':')))
else:
    C=json.loads(Path(args.certificate).read_bytes())
u=F(1,1<<53)
coefficient_error_multiplier=F(4096)*u/(1-F(4096)*u)*6**4
for R,L,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
    e=(rho+1/rho-2)/4
    eta=(1-e*(R-1))/(1+e*(R+1))
    coefficient_error_multiplier+=F(8,3)*L*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
A=[]
for center,upper in zip(C['ordered_center_dyadics'],C['ordered_envelope_caps'],strict=True):
    y=F(center);cap=F(*map(int,upper))
    err=coefficient_error_multiplier*cap+F(1,10**100)
    A.append((y-err,y+err))
assert len(A)==8 and all(a>0 for a,b in A[:7]) and A[7][1]<0
def eval_posinterval(X,x):
    return tuple(sum(w[j]*x**k for k,w in enumerate(X)) for j in range(2))
left=F(81,5)
right=F(169,10)
Aleft=eval_posinterval(A,left/1000)
Aright=eval_posinterval(A,right/1000)
assert Aleft[0]>0>Aright[1]
print('g0=1: one simple positive xi root in',left,right)
print('endpoint strict lower and upper',float(Aleft[0]),float(Aright[1]))
M=[F(2**(k+2)-2,(k+1)*(k+2)) for k in range(8)]
R=[None]*8
for i in range(7,-1,-1):
    T=[F(comb(k,i),1000**(k-i))*M[k-i] for k in range(i+1,8)]
    R[i]=(A[i][0]-sum(c*R[k][1] for k,c in enumerate(T,i+1)),
          A[i][1]-sum(c*R[k][0] for k,c in enumerate(T,i+1)))
t=F(19,1000)
U=[sum(R[k][1]*comb(k,j)*t**(k-j) for k in range(j,8)) for j in range(8)]
assert all(x<0 for x in U)
print('all xi>=19 and every g0>0: strictly negative complete stripped period')
print('UNSHIFTED TRANSLATED UPPERS',*[f'{float(x):.10e}' for x in U])
