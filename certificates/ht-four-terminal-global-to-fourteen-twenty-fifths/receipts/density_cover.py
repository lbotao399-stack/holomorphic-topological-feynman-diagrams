from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
import hashlib
H={
 'finite_first.log':'0745b620ed9cce5e3bd446f9d24eae87a89cf26f732c3677ebeff99eb24a07a9',
 'finite_low3.log':'1d8e34f37f5e81e62003925081d68211b7655cfd55308296cc69572e02533838',
 'finite_middle_prefix.log':'0a7ff30e0dd042150d820d543192b1b97c19b4c27e4a780406184d9fa2b477d8',
 'finite_middle_repair.log':'9d22fcc8c19ad337a241454d3dc9eaeb197333a5eceb730df22176233937be51',
 'finite_high4.log':'3d3756649cd5e0fdfe6de05ac62f086b14a8606b03c5f878369082994f9bafac',
}
tlo,thi=F(27,50),F(14,25)
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100',
                '27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
shape_positive=('BC lower ','AC+BC/2 lower ','left slope signed lower ','right slope signed lower ')
shape_negative=('left height upper ','right height upper ','endpoint primitive upper ')
actual=[]
for name,n in zip(H,[1,3,3,2,4]):
 b=Path(name).read_bytes()
 assert hashlib.sha256(b).hexdigest()==H[name]
 s=b.decode().splitlines()
 assert s[-1].startswith('PASS:') and s[-1].endswith('to 14/25')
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
  assert s[-1]=='PASS: one finite lowest-b density cell to 14/25'
  # The standalone immutable runner fixes this one leaf; it does not print four coordinates.
  local=[(F(26,25),F(209,200),tlo,thi)]
 else:
  local=[tuple(map(F,r.split()[-4:])) for r in s if r.startswith('PASS: finite thin density leaf ')]
 assert len(local)==n
 actual+=local
expected=[]
for a,b in pairwise(edges):
 if (a,b)==(F(109,100),F(11,10)):
  assert tlo<F(11,20)<thi
  expected += [(a,b,tlo,F(11,20)),(a,b,F(11,20),thi)]
 else: expected.append((a,b,tlo,thi))
assert actual==expected
print('PASS exact finite density cover: thirteen closed finite density rectangles, all shape signs and both masses.')
