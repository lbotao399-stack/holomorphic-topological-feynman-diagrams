from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
import hashlib
H={
 'finite_first.log':'565928849b2d5e5554fe8331442d44e8804e93aab81f251e1534155114ca0f87',
 'finite_low3.log':'89ae8d23ccfd8ba69b081f0e2d4a1a1018e57f71b14a7c7d6b774133b91ad471',
 'finite_middle4.log':'0b5208f89add7c3807626697ee0a277697fab04ea81df46ec0193817c2198e3d',
 'finite_high4.log':'78c3f675cac8078a95ba206cd47c6cffab147f1fd53d77c7bd0187698b1af68a',
}
tlo,thi=F(1,2),F(13,25)
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100',
                '27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
shape_positive=('BC lower ','AC+BC/2 lower ','left slope signed lower ','right slope signed lower ')
shape_negative=('left height upper ','right height upper ','endpoint primitive upper ')
actual=[]
for name,n in zip(H,[1,3,4,4]):
 b=Path(name).read_bytes()
 assert hashlib.sha256(b).hexdigest()==H[name]
 s=b.decode().splitlines()
 assert s[-1].startswith('PASS:') and s[-1].endswith('to 13/25')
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
  assert s[-1]=='PASS: one finite lowest-b density cell to 13/25'
  # The standalone immutable runner fixes this one leaf; it does not print four coordinates.
  local=[(F(26,25),F(209,200),tlo,thi)]
 else:
  local=[tuple(map(F,r.split()[-4:])) for r in s if r.startswith('PASS: finite thin density leaf ')]
 assert len(local)==n
 actual+=local
assert actual==[(a,b,tlo,thi) for a,b in pairwise(edges)]
print('PASS exact finite density cover: twelve closed same-time leaves, all shape signs and both masses.')
