from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
pins={
 'early_density.log':'a854604dc7ddfd5df68c881986eaa5b17125099edbffacec23ffe50c61de3cae',
 'middle_density.log':'10879a702d22e1d06b09240cf9ad07d86abadb53d68ca96194f88e87adbce641',
 'outer_split_density.log':'7b7b4cdd99b683c1ee578d89d7c83c1c4204755872c6b7da0cfc72715fbd6a36',
 'early_source.log':'192c3cab46fd24812b53800764d98d2a03072ee39b74a97dd705e9148c9a7380',
 'late_source.log':'d9ee63fc0247e9d23a41cfe8002edc42fd80b523cf16c665c0c26ff25837b540',
}
for p,h in pins.items():assert sha256(Path(p).read_bytes()).hexdigest()==h
d=list(map(F,['0','1/200','1/100','7/400','1/40','1/32','1/26']))
t0,t1=F(21,50),F(11,25)
C=list(map(F,['11/7','1463/937','2189/1411','8723/5677','869/571','77/51']))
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
for p,a,b,mmin in [('early',F(0),F(7,400),F(39,10)),('late',F(7,400),F(1,26),F(97,100))]:
 s=Path(p+'_source.log').read_text().splitlines(); w=s[0].split()
 q0,q1=(2-b)*t0/(1+t0),(2-a)*t1/(1+t1)
 assert w[:4]==['source_Q_bounds',str(q0),str(q1),'corner_lower']
 C0,L,M=map(F,(w[4],w[6],w[8]));assert C0-L==M>mmin
 assert s[-2:]==[f'PASS: strict moving positive witness on {p} scaled cell','EXIT=0']
 assert F(7,4)/b>=45 and q1<1
print('PASS: exact six scaled density leaves and two moving-source panels, closed common seams and denominator caps.')
