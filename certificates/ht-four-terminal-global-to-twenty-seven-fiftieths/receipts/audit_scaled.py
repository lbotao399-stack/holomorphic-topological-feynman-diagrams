from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
pins={
 'early_density.log':'fe85ca938c79a2d8065357953440aa0bbafa8e7d571aceb425410fe0a88cbf16',
 'middle_density.log':'9fd89fffddd9fe7d323accce8951602f691ca9c25eceea7e9aa9e951727917d2',
 'outer_split_density.log':'a65ac5d990aaeec7764769b4afc8bef4943874827407b76b09314c01e723849d',
 'early_source.log':'acf46adc55ad135afe0dc65ab625134932034ee135637396921691e9d723032b',
 'late_source.log':'c3f419605114dc44d74b48954eb705e9f2f5f3c1e64d1846e25525c560cace5a',
}
for p,h in pins.items():assert sha256(Path(p).read_bytes()).hexdigest()==h
d=list(map(F,['0','1/200','1/100','7/400','1/40','1/32','1/28','1/26']))
t0,t1=F(13,25),F(27,50)
C=list(map(F,['54/23','1539/661','5373/2327','21411/9389','2133/947','243/109','135/61']))
for v,c in zip(d,C):assert (2-v)*t1/(1-(1-v)*t1)==c
D=[]
for p,n in [('early',3),('middle',1),('outer_split',3)]:
 s=Path(p+'_density.log').read_text().splitlines()
 assert s[-1]==f'PASS: {p} full scaled density stage to 27/50'
 leaves=[tuple(map(F,l.split()[-4:])) for l in s if l.startswith('PASS: scaled density leaf ')]
 assert len(leaves)==n
 D+=leaves
 for tag,sg in [('BC lower ',1),('AC+BC/2 lower ',1),('left slope signed lower ',1),('right slope signed lower ',1),('left height_upper ',-1),('right height_upper ',-1)]:
  vals=[F(l[len(tag):]) for l in s if l.startswith(tag)]
  assert len(vals)==n and all(sg*v>0 for v in vals)
 P=[l.split() for l in s if l.startswith('P_upper ')]
 R=[l.split() for l in s if l.startswith('R_lower ')]
 assert len(P)==len(R)==n
 for a,b in zip(P,R):
  assert a[0::2]==['P_upper','LM_lower','LM_margin'] and b[0::2]==['R_lower','RM_margin']
  P0,L,G,R0,H=map(F,(a[1],a[3],a[5],b[1],b[3]))
  assert L-P0==G>0 and R0-P0==H>0
assert D==[(a,b,t0,t1) for a,b in pairwise(d)]
def exact_source(line, a, b, floor):
 w=line.split()
 q0,q1=(2-b)*t0/(1+t0),(2-a)*t1/(1+t1)
 assert w[:4]==['source_Q_bounds',str(q0),str(q1),'corner_lower']
 C0,L,M=map(F,(w[4],w[6],w[8]))
 assert C0-L==M>floor
 assert F(7,4)/b>=45 and q1<1
early=Path('early_source.log').read_text().splitlines()
assert early[-1]=='PASS: strict moving positive witness on early scaled cell'
exact_source(early[0], F(0),F(7,400),F(1))
late=Path('late_source.log').read_text().splitlines()
assert late[-1]=='PASS: all four late source leaves through 27/50'
assert len(late)==13
for i,(a,b,floor) in enumerate(zip(d[3:-1],d[4:],map(F,['1','1','1','1']))):
 assert late[3*i]==f'begin physical delta leaf {a} {b} {t0} {t1}'
 exact_source(late[3*i+1],a,b,floor)
 assert late[3*i+2]=='PASS: strict moving positive witness on late scaled cell'
print('PASS: exact seven scaled density leaves and five moving-source panels, closed common seams and denominator caps.')
