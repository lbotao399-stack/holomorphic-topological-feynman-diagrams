from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
import sys,re
lines=Path(sys.argv[1]).read_text().splitlines()
out={}
for kind in ('scaled','finite'):
 cover=defaultdict(list)
 for line in lines:
  a=line.split()
  if a[:3]==['certified',kind,'slab']:
   lo,hi,tl,th=map(F,a[3:7]);p,l,r=map(F,a[7:10])
   assert lo<hi and 0<=tl<th<=F(1,25) and min(l,r)>p
   cover[lo,hi].append((tl,th))
 ordered=sorted(cover)
 expected_left=F(0) if kind=='scaled' else F(26,25)
 expected_right=F(1,26) if kind=='scaled' else F(6,5)
 expected_num=4 if kind=='scaled' else 22
 assert len(ordered)==expected_num,(kind,'covered ratio tile count',len(ordered),expected_num)
 assert ordered[0][0]==expected_left and ordered[-1][1]==expected_right
 for previous,next_ in zip(ordered,ordered[1:]):
  assert previous[1]==next_[0]
 counts=defaultdict(int)
 for k in ordered:
  T=sorted(cover[k]);assert T[0][0]==0 and T[-1][1]==F(1,25),(kind,k,T)
  for f,g in zip(T,T[1:]):assert f[1]==g[0],(kind,k,T)
  counts[len(T)]+=1
 out[kind]=(sum(map(len,cover.values())),dict(counts))
assert sum('moving positive witness and negative origin hold .04 scaled band' in l for l in lines)==1
assert sum('positive actual moving-block witness' in l for l in lines)==2
assert sum('negative actual full-band origin' in l for l in lines)==2
assert len([l for l in lines if l.startswith('chain exit=')])==1
assert any(l.startswith('chain exit=0 ') for l in lines)
for kind,(total,n) in out.items():print(kind,'exact coverage passes; successful leaves',total,'ratio tiles grouped by leaf count',n)
print('All four serial files returned success; no missing or double-covered slab interiors.')
