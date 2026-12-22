from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
pins={
 'early_density.log':'26fdc85041a47c2b6c02ded74822cd72c7bccd85b47b4ccb43be6ee8cb6eaf70',
 'middle_density.log':'12725934eea72523e94a7edb1a41ba73d3bab953f67c59bc438c92585d77136d',
 'outer_split_density.log':'e2b4e5e0654d8419301bbf37112a890c8f0f352c9bcffa1a85045810c76c7419',
 'early_source.log':'4eb23f88a347ab41ef3b2229773587a6737e7958aa6fb6e3fafb91f9cca17953',
 'late_source.log':'a1f228f9f08de411ea533b33c6017397c14222656633f7240e6215fd2a3d921b',
}
for p,h in pins.items():assert sha256(Path(p).read_bytes()).hexdigest()==h
d=list(map(F,['0','1/200','1/100','7/400','1/40','1/32','1/28','1/26']))
t0,t1=F(23,50),F(12,25)
C=list(map(F,['24/13','1197/653','597/328','2379/1321','237/133','189/107','165/94']))
for v,c in zip(d,C):assert (2-v)*t1/(1-(1-v)*t1)==c
D=[]
for p,n in [('early',3),('middle',1),('outer_split',3)]:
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
exact_source(early[0], F(0),F(7,400),F(248,100))
late=Path('late_source.log').read_text().splitlines()
assert late[-2:]==['PASS: all four late source leaves through 12/25','EXIT=0']
assert len(late)==14
for i,(a,b,floor) in enumerate(zip(d[3:-1],d[4:],map(F,['175/100','102/100','54/100','27/100']))):
 assert late[3*i]==f'begin physical delta leaf {a} {b} {t0} {t1}'
 exact_source(late[3*i+1],a,b,floor)
 assert late[3*i+2]=='PASS: strict moving positive witness on late scaled cell'
print('PASS: exact seven scaled density leaves and five moving-source panels, closed common seams and denominator caps.')
