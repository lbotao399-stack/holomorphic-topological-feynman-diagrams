from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
import hashlib
H={
 'finite_first.log':'3712309b9af46e5e28b48e5e701391c4a2b6803332ea06ae59e34f9850419fe6',
 'finite_low3.log':'2c660805d47ae5a99d5d7af97e7c620447c95f0ce7ec5ed14537e8c9b2887e23',
 'finite_middle4.log':'4926d3c5da75a5126e5dbd718007a695e339a044b6061fcb4f056c8b2080f8d2',
 'finite_high4.log':'1334d5e4509e44c78c4f8b9385987ece24e122b80af571bf94d7022d58e3f57d',
}
tlo,thi=F(12,25),F(1,2)
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100',
                '27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
shape_positive=('BC lower ','AC+BC/2 lower ','left slope signed lower ','right slope signed lower ')
shape_negative=('left height upper ','right height upper ','endpoint primitive upper ')
actual=[]
for name,n in zip(H,[1,3,4,4]):
 b=Path(name).read_bytes()
 assert hashlib.sha256(b).hexdigest()==H[name]
 s=b.decode().splitlines()
 assert s[-1].startswith('PASS:') and s[-1].endswith('to 1/2')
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
  assert s[-1]=='PASS: one finite lowest-b density cell to 1/2'
  # The standalone immutable runner fixes this one leaf; it does not print four coordinates.
  local=[(F(26,25),F(209,200),tlo,thi)]
 else:
  local=[tuple(map(F,r.split()[-4:])) for r in s if r.startswith('PASS: finite thin density leaf ')]
 assert len(local)==n
 actual+=local
assert actual==[(a,b,tlo,thi) for a,b in pairwise(edges)]
print('PASS exact finite density cover: twelve closed same-time leaves, all shape signs and both masses.')
