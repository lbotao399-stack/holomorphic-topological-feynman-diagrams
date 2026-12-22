from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
import hashlib
H={
 'first.log':'cf8207adfd1bd16fa72384a63bfe3ee357cdce8c80ff669efe97318d9c7231ae',
 'ht_finite_remaining_to_7_20_low3_approved_1.log':'7c8b3e7070b3125265003440788f5cdc26e0a454f0be02d1f38ef9c8044257ce',
 'ht_finite_remaining_to_7_20_middle4_approved_1.log':'523daadfdde0d7c90f6fde95f7bdb3fa7c6f426e70af56c97ef637873fae0f98',
 'ht_finite_remaining_to_7_20_high4_approved_1.log':'fdce8c0d73b64cf2c72bef2340346a4fdb7042988dc3064c4a6951f001a2a8a6',
}
tlo,thi=F(17,50),F(7,20)
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100',
                '27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
shape_positive=('BC lower ','AC+BC/2 lower ','left slope signed lower ','right slope signed lower ')
shape_negative=('left height upper ','right height upper ','endpoint primitive upper ')
actual=[]
for name,n in zip(H,[1,3,4,4]):
 b=Path(name).read_bytes()
 assert hashlib.sha256(b).hexdigest()==H[name]
 s=b.decode().splitlines()
 assert s[-1]==('PASS: one finite lowest-b density cell to 7/20' if n==1 else 'EXIT 0 TEE 0')
 for k in shape_positive+shape_negative:
  v=[F(l[len(k):]) for l in s if l.startswith(k)]
  assert len(v)==n
  assert all(q>0 if k in shape_positive else q<0 for q in v)
 P=[r.split() for r in s if r.startswith('P_upper ')]
 R=[r.split() for r in s if r.startswith('RM_lower ')]
 assert len(P)==len(R)==n
 for p,r in zip(P,R):
  assert p[0::2]==['P_upper','LM_lower','LM_margin'] and r[0::2]==['RM_lower','RM_margin']
  a,b,d,c,e=map(F,(p[1],p[3],p[5],r[1],r[3]))
  assert a>=0 and b-a==d>0 and c-a==e>0
 if n==1:
  # The standalone immutable runner fixes this one leaf; it does not print four coordinates.
  local=[(F(26,25),F(209,200),tlo,thi)]
 else:
  local=[tuple(map(F,r.split()[-4:])) for r in s if r.startswith('PASS: finite thin density leaf ')]
 assert len(local)==n
 actual+=local
assert actual==[(a,b,tlo,thi) for a,b in pairwise(edges)]
print('PASS exact finite density cover: twelve closed same-time leaves, all shape signs and both masses.')
