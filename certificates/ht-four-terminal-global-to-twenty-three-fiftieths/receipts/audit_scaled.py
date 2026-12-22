from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
pins={
 'early_density.log':'96ed65076a3837118c0ba31203d8620db62bed67aa31881bea7d3e2d8b03d8f4',
 'middle_density.log':'ca035dc433aa6aafb0eee4cb209a7d1d33b09c1072fa6f3f65ea008e73fde116',
 'outer_split_density.log':'4f970ee89f5d4e689a64c80ce4c7e76ea067e77615562555631dd1587c0e8ce4',
 'early_source.log':'8bec11cd416df7662447d5d1611050fe42af642075f1d3b950074f1b1332bfd1',
 'late_source.log':'d0e7347bc4ea5c006f494f64c57fa1378f50fed334db414680ce09451158396f',
}
for p,h in pins.items():assert sha256(Path(p).read_bytes()).hexdigest()==h
d=list(map(F,['0','1/200','1/100','7/400','1/40','1/32','1/26']))
t0,t1=F(11,25),F(23,50)
C=list(map(F,['46/27','9177/5423','4577/2723','18239/10961','1817/1103','1449/887']))
for v,c in zip(d,C):assert (2-v)*t1/(1-(1-v)*t1)==c
D=[]
for p,n in [('early',3),('middle',1),('outer_split',2)]:
 s=Path(p+'_density.log').read_text().splitlines()
 assert s[-1]=='EXIT 0 TEE 0'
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
assert early[-2:]==['PASS: strict moving positive witness on early scaled cell','EXIT=0']
exact_source(early[0], F(0),F(7,400),F(314,100))
late=Path('late_source.log').read_text().splitlines()
assert late[-2:]==['PASS: all three late source leaves through 23/50','EXIT=0']
assert len(late)==11
for i,(a,b,floor) in enumerate(zip(d[3:-1],d[4:],map(F,['236/100','159/100','68/100']))):
 assert late[3*i]==f'begin physical delta leaf {a} {b} {t0} {t1}'
 exact_source(late[3*i+1],a,b,floor)
 assert late[3*i+2]=='PASS: strict moving positive witness on late scaled cell'
print('PASS: exact six scaled density leaves and four moving-source panels, closed common seams and denominator caps.')
