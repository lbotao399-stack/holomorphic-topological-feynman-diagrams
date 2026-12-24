from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
import hashlib
H={
 'finite_first.log':'5f89c338b78ac506b299033d93daa0b3ed2e3aaa85f8a7b3be54a8eb2076a215',
 'finite_low3.log':'675507fb7afb301d7aa132899a9286b2978aa769a21cc786c8d73dc90586c350',
 'finite_middle4.log':'2b37698b3e5e6fca1a46256b81f7d56bd28282fdff8bf82200b2978993d2be53',
 'finite_high4.log':'67eb969089e7e0b0c70d2fd70d03f8d1501e5ce362a5e6630a928fa349e94af6',
}
tlo,thi=F(21,50),F(11,25)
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
  assert s[-2]=='PASS: one finite lowest-b density cell to 11/25'
  # The standalone immutable runner fixes this one leaf; it does not print four coordinates.
  local=[(F(26,25),F(209,200),tlo,thi)]
 else:
  local=[tuple(map(F,r.split()[-4:])) for r in s if r.startswith('PASS: finite thin density leaf ')]
 assert len(local)==n
 actual+=local
assert actual==[(a,b,tlo,thi) for a,b in pairwise(edges)]
print('PASS exact finite density cover: twelve closed same-time leaves, all shape signs and both masses.')
