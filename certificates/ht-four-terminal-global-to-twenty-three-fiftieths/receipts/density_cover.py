from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
import hashlib
H={
 'finite_first.log':'1503a3ae755f7b657842a3a9fc16051ab68d8b06031388bffc66da6508f85c69',
 'finite_low3.log':'2be6004076d860c00778f05c2eb4f679a751138589fe6d8c85971b485f590301',
 'finite_middle4.log':'7e94eb182034af21519cce36f028c866d31300eb31feb072c0a96028482ed6b9',
 'finite_high4.log':'65df3761be9ff6bab153d04acb4b05580ff612e969c7663268df20c0660ca9c0',
}
tlo,thi=F(11,25),F(23,50)
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100',
                '27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
shape_positive=('BC lower ','AC+BC/2 lower ','left slope signed lower ','right slope signed lower ')
shape_negative=('left height upper ','right height upper ','endpoint primitive upper ')
actual=[]
for name,n in zip(H,[1,3,4,4]):
 b=Path(name).read_bytes()
 assert hashlib.sha256(b).hexdigest()==H[name]
 s=b.decode().splitlines()
 assert s[-1]=='EXIT 0 TEE 0'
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
  assert s[-2]=='PASS: one finite lowest-b density cell to 23/50'
  # The standalone immutable runner fixes this one leaf; it does not print four coordinates.
  local=[(F(26,25),F(209,200),tlo,thi)]
 else:
  local=[tuple(map(F,r.split()[-4:])) for r in s if r.startswith('PASS: finite thin density leaf ')]
 assert len(local)==n
 actual+=local
assert actual==[(a,b,tlo,thi) for a,b in pairwise(edges)]
print('PASS exact finite density cover: twelve closed same-time leaves, all shape signs and both masses.')
