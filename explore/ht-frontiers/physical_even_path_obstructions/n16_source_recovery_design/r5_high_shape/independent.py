"""R5 high-only guard check with independently converted Bernstein and heat formula."""
import argparse,hashlib,json,sys
from fractions import Fraction as F
from itertools import product
from math import comb
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('affine',type=Path);a=p.parse_args()
if not __debug__:p.error('assertions required')
sys.set_int_max_str_digits(0)
b=a.affine.read_bytes()
assert hashlib.sha256(b).hexdigest()=='709422610b1b4dff20eca8c2bb806964de94f75fde85081a8dc24b19089e2d00'
J=json.loads(b)
assert J['t']=='1/5' and J['normalization']=='10^28 r^-7 Q(r,rz,0)'
B={t:list(map(F,x)) for t,x in J['inputs'].items()}
V=[{t:F(q) for t,q in x.items()} for x in J['rows']]
assert set().union(*[set(v) for v in V[2:]]).isdisjoint({'J','T1'})
def scale(x,s):return {j:s*t for j,t in x.items() if s*t}
def combine(seq):
 z={}
 for x in seq:
  for j,q in x.items():z[j]=z.get(j,0)+q
 return {j:v for j,v in z.items() if v}
def lo(x):return sum(min(q*l,q*h) for j,q in x.items() for l,h in [B[j]])
def hi(x):return -lo(scale(x,-1))
def diff(L,n=1):
 for _ in range(n):L=[scale(q,i) for i,q in enumerate(L) if i]
 return L
def bern(poly,l,u):
 n=len(poly)-1
 # first re-centre raw monomial coefficients in the local x=l+(u-l)t chart
 local=[combine(scale(poly[k],F(comb(k,j))*l**(k-j)*(u-l)**j) for k in range(j,n+1)) for j in range(n+1)]
 return [combine(scale(local[j],F(comb(i,j),comb(n,j))) for j in range(i+1)) for i in range(n+1)]
def shift(P,x):
 # Horner polynomial composition by the affine u+x, different from binomial sum.
 Q=[{}]
 for c in P[::-1]:
  prev=Q
  Q=[combine((scale(prev[0],x),c))]
  Q += [combine((scale(prev[j],x),prev[j-1])) for j in range(1,len(prev))]
  Q.append(prev[-1])
 return Q[:len(P)]
A=diff(V,3); E=diff(V,2)
m=[F(1)]+[F(0)]*7
for _ in range(10):
 m=[sum(m[i]*F(comb(j,i),j-i+1) for i in range(j+1)) for j in range(8)]
m=[v/5**j for j,v in enumerate(m)]
assert m[:4]==[F(1),F(1),F(31,30),F(11,10)]
K=[scale(q,m[i]) for i,q in enumerate(E)]
H=[scale(q,m[i]) for i,q in enumerate(A)]
raw_pos=min(lo(v) for j in range(13) for v in bern(A,F(j,4),F(j+1,4)))
raw_der=min(-hi(v) for v in shift(diff(A),F(13,4)))
raw_neg=-hi(combine(scale(v,F(4)**i) for i,v in enumerate(A)))
ka=min(lo(v) for j in range(16) for v in bern(K,F(j,4),F(j+1,4)))
ha=min(-hi(v) for v in shift(H,F(4)))
ra=[raw_pos,raw_der,raw_neg,ka,ha]
assert min(ra)>0
assert [v.numerator//v.denominator for v in ra]==[81,2403,4233,12,723]
print('independent two-stage Bernstein, Horner shift and uniform recurrence 5 exact guard floors:',
      *[v.numerator//v.denominator for v in ra])
print('P''' + "' third derivative unique simple positive-to-negative crossing; K(0)>0 low y, H(0)<0 high y")
