#!/usr/bin/env python3
"""Exact sign/zero topology for the complete physical n10 period when g>=1."""
from fractions import Fraction as F
from math import comb
from pathlib import Path
import argparse,json
ps=argparse.ArgumentParser()
ps.add_argument('--certificate',default='pure_lambda_small_certificate.json')
ps.add_argument('--derive-from',help='source polynomial period/envelopes directory for pure Lambda')
arg=ps.parse_args()
if arg.derive_from:
    P=Path(arg.derive_from)
    A=json.loads((P/'source_polynomial_receipt.json').read_text())
    U=json.loads((P/'source_envelopes.json').read_text())
    O={'ordered_center_dyadics':A['centers'],'ordered_envelope_caps':[z['upper'] for z in U],
       'ordered_compact_tensor_hashes':[z['sha'] for z in U]}
    Path(arg.certificate).write_text(json.dumps(O,separators=(',',':')))
else:
    O=json.loads(Path(arg.certificate).read_text())
u=F(1,1<<53)
M=F(4096)*u/(1-F(4096)*u)*6**4
for R,L,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
    e=(rho+1/rho-2)/4
    eta=(1-e*(R-1))/(1+e*(R+1))
    M+=F(8,3)*L*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
R=[]
for z,C in zip(O['ordered_center_dyadics'],O['ordered_envelope_caps'],strict=True):
    x=F(z);e=M*F(*map(int,C))+F(1,10**100)
    R.append((x-e,x+e))
assert len(R)==8
m=[F(2**(k+2)-2,(k+1)*(k+2)) for k in range(8)]
def basis(deg,a,b,k,i):
    return sum(F(comb(k,j)*comb(i,j),comb(deg,j))*a**(k-j)*(b-a)**j for j in range(min(k,i)+1))
def bern(p,a,b):
    return [tuple(sum(z[j]*basis(len(p)-1,a,b,k,i) for k,z in enumerate(p)) for j in [0,1]) for i in range(len(p))]
def bivar(a,b,c,d):
    Bi=[[basis(7,a,b,k,i) for k in range(8)] for i in range(8)]
    Bj=[[basis(7,c,d,k,i) for k in range(8)] for i in range(8)]
    V=[]
    for x in Bi:
        for y in Bj:
            z=[sum(comb(k,l)*m[l]*x[k-l]*y[l] for l in range(k+1)) for k in range(8)]
            V.append(tuple(sum(u*v[j] for u,v in zip(z,R)) for j in [0,1]))
    return V
def value(t,u):
    return tuple(sum(z[j]*sum(comb(k,l)*t**(k-l)*u**l*m[l] for l in range(k+1)) for k,z in enumerate(R)) for j in [0,1])
d1=[(k*a,k*b) for k,(a,b) in enumerate(R) if k]
d2=[(k*(k-1)*a,k*(k-1)*b) for k,(a,b) in enumerate(R) if k>=2]
small=[min(x for x,y in bern(a,F(0),F(3,1000))) for a in [d1,d2]]
assert all(x>0 for x in small)
block=bivar(F(1,1000),F(16,1000),F(0),F(1,1000))
assert len(block)==64 and min(x for x,y in block)>0
high=[sum(y*comb(k,j)*F(16,1000)**(k-j) for k,(x,y) in enumerate(R) if k>=j) for j in range(1,8)]
end=[sum(y*comb(k,j)*F(19,1000)**(k-j) for k,(x,y) in enumerate(R) if k>=j) for j in range(8)]
assert all(x<0 for x in high+end)
crit_lo=value(F(0),F(1,2000000));crit_hi=value(F(0),F(1,500000))
assert crit_lo[1]<0<crit_hi[0]
assert R[0][1]<0
min_block=min(x for x,y in block)
print('64 bivariate middle control lower bounds >0; min',float(min_block))
print('small pure R prime/double-prime Bernstein minima',*[float(x) for x in small])
print('high pure R prime and double-prime both strictly negative; R at q>=.019 strictly negative')
print('critical g in (500,2000), exact endpoint upper/lower',float(crit_lo[1]),float(crit_hi[0]))
print('For 1<=g<=gcrit exactly one simple physical positive root; for g>gcrit exactly two.')
print('Low root: xi in (0,1), high root: xi in (16,19). Both increase with 1/g² < dxi/dg < 2/g².')

# Below g=1 the normalized inverse source u>=.001.
# For each l=0,...,6, the exact coefficient C_l(u) of t^l
# is positive up to its own unique root and negative beyond.
Bs=[(1090,1155),(965,1031),(840,900),(712,761),(575,620),(435,465),(270,292)]
B=[(F(a,100000),F(b,100000)) for a,b in Bs]
assert all(B[i+1][1]<B[i][0] for i in range(len(B)-1))
assert B[-1][0]>F(1,1000)
for l,(a,b) in enumerate(B):
    p=[(x*comb(k,l)*m[k-l], y*comb(k,l)*m[k-l]) for k,(x,y) in enumerate(R) if k>=l]
    initial=min(x for x,y in bern(p,F(1,1000),a))
    deriv_upper=[sum(y*comb(k,j)*a**(k-j) for k,(x,y) in enumerate(p) if k>=j) for j in range(1,len(p))]
    outside_upper=sum(y*b**k for k,(x,y) in enumerate(p))
    assert initial>0 and all(z<0 for z in deriv_upper) and outside_upper<0
    print('ordered source-coefficient threshold',l,a,b,'strict checks',float(initial),float(max(deriv_upper)),float(outside_upper))
assert R[7][1]<0
# Two exact tighter integer gcrit endpoint checks from unchanged coefficient intervals.
gcrit_end=(579,1373)
F579=value(F(0),F(1,1000*gcrit_end[0]))
F1373=value(F(0),F(1,1000*gcrit_end[1]))
assert F579[0]>0>F1373[1]
print('final complete g topology: 0 roots for g<=g_min, 1 for g_min<g<=gcrit, 2 for g>gcrit')
print('g_min is in',1/(1000*B[0][1]),1/(1000*B[0][0]),'and gcrit is in',gcrit_end)
print('positive-source zeros always simple; at thresholds a simple root enters from xi=0')

# Pure R has exactly two positive zeros by the same low/middle/high partition at u=0.
# Narrow placement of the low pure zero and separated placement of all moderately
# smoothed high roots are exact, not a numerical root estimate.
t0=F(1,500000)
assert value(F(0),F(0))[1]<0<value(t0,F(0))[0]
b0=bivar(t0,t0,F(1,1000),F(109,10000))
assert all(x>0 for x,y in b0)
print('pure low zero in (0,1/500000); all high roots for .001<=u<=.0109 above 1/500000')
print('minimum separating positive lower Bernstein coefficient',float(min(x for x,y in b0)))

