from fractions import Fraction as F
from pathlib import Path
from itertools import pairwise
def rows(f,tag):
 out=[]
 for r in Path(f).read_text().splitlines():
  w=r.split()
  if w[:3]==[tag,'b','leaf']:
   assert w[5:8]==['normalized','source','lower']
   out.append((F(w[3]),F(w[4]),F(w[-1])))
 return out
first=Path('first18.log').read_text().splitlines()
assert first[-1]=='PASS: strict finite phase-18 source by one-axis Taylor/Bernstein contraction'
f=F(first[-2].split()[-1]); assert f>1453274
a=rows('middle18.log','phase18')
assert len(a)==10 and all(q>F(1,10**6) for _,_,q in a[:9])
assert a[9][:2]==(F(23,20),F(47,40)) and a[9][2]<=F(1,10**6)
b=rows('high12.log','phase12')
assert len(b)==2 and all(q>F(1,10**6) for _,_,q in b)
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100',
                '27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
cover=[(F(26,25),F(209,200),f)]+a[:9]+b
assert [(u,v) for u,v,_ in cover]==list(pairwise(edges))
assert min(q for _,_,q in cover)>11832
print('PASS: all twelve exact finite source leaves; phase18 through b=23/20, phase12 at and above seam.')
