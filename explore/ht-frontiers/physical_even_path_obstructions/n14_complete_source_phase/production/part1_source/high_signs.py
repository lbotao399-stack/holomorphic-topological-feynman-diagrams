from pathlib import Path
from fractions import Fraction as F
from math import prod,comb
import json,hashlib,sys
base=Path(sys.argv[1]);pins={}
def get(path):
 p=base/path;x=p.read_bytes();pins[path]=hashlib.sha256(x).hexdigest();return json.loads(x)
L=[tuple(map(F,c)) for c in get('ht_r2_source_only_release_20261221/receipts/coefficient_box.json')['coefficients']]
# This box is r2, not the limiting box.
R=[tuple(map(F,c)) for c in get('ht_n10_limiting_source1_4_20261221/limiting_positive_roots_receipt.json')['interval_coefficients']]
P=get('ht_r2_source_only_release_20261221/pure_lambda_small_certificate.json')
u=F(1,1<<53);M=4096*u/(1-4096*u)*6**4
for H,E,rho,n in [(23,45,F(4,3),74),(27,39,F(21,16),79),(27,39,F(21,16),79),(35,29,F(51,40),90)]:
 e=(rho+1/rho-2)/4;eta=(1-e*(H-1))/(1+e*(H+1));M+=F(8,3)*E*6**3*eta**(-16)*rho**(1-2*n)/(rho-1)
def ref(k):
 a=F(P['ordered_center_dyadics'][k]); d=M*F(*map(int,P['ordered_envelope_caps'][k]))+F(1,10**100)
 b=F(prod(range(5,18,2)),2**7)*F(10**28,1000**k)
 return (a-d)*b,(a+d)*b
def jet(k):
 d=get(f'ht_all_even_threshold_drift_20261221/tensors/newtonB{k}.moments.90-95-95-110.json')
 c=F(d['center']);r=sum(map(F,d['analytic']))+F(d['arithmetic'])
 assert (c-r,c+r)==tuple(F(d[x]) for x in ('lower','upper'))
 return (c-r)*10**28,(c+r)*10**28
def lin(*terms):
 v=[sorted((F(w)*a,F(w)*b)) for w,(a,b) in terms]
 return tuple(map(sum,zip(*v)))
C={4:lin((F(10,27),R[4]),(F(2,27),jet(4)),(-F(1,27),ref(4)),(F(16,27),L[4])),
5:lin((F(14,27),R[5]),(F(1,9),ref(5)),(F(1,9),jet(5))),
6:lin((F(2,3),R[6]),(F(1,3),ref(6))),7:ref(7)}
for k,v in C.items():print(k,*map(float,v))
assert C[7][1]<0<C[6][0]
for k in (6,5,4):
 a=[]
 for j in range(k,8):
  # M_j of V6/3 obtained by convolution below.
  m=[F(1)]+[F(0)]*3
  for _ in range(6):m=[sum(comb(n,i)*m[i]/(n-i+1) for i in range(n+1)) for n in range(4)]
  a.append(lin((comb(j,k)*m[j-k]/3**(j-k),C[j])))
 for x in map(F,['0','0.1','0.25','0.5','1','1.5','2','3','4']):
  v=lin(*[(x**i,b) for i,b in enumerate(a)])
  print(k,x, '+' if v[0]>0 else '-' if v[1]<0 else '?')
print(json.dumps(dict(coefficients={k:list(map(str,v)) for k,v in C.items()},pins=pins)))
# Exact physical coefficient sign changes; no amplitude root inference.
m=[F(1)]+[F(0)]*3
for _ in range(6):m=[sum(comb(n,i)*m[i]/(n-i+1) for i in range(n+1)) for n in range(4)]
def value(k,y):
 y=F(y)
 return lin(*[(comb(j,k)*m[j-k]*(y/3)**(j-k),C[j]) for j in range(k,8)])
for k,tests in [(6,[('1',1),('1.5',-1)]),(5,[('0',-1),('.1',1),('2',1),('3',-1)]),(4,[('.1',-1),('.25',1),('3',1),('4',-1)])]:
 for y,sgn in tests:
  l,h=value(k,y)
  assert l>0 if sgn>0 else h<0
print('Exact physical high coefficient switch brackets passed; not an amplitude zero certificate.')
