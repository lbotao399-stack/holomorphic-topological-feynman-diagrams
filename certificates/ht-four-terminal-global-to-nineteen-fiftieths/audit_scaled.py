from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
pins={
 'early_density.log':'e91eead307d9d8200d8c927074da25fd1861a678ecbaeab1be4d85a40c35723d',
 'late_density.log':'ad424516cff31577ced31533a950030bad08a2feb4b86e6745aea415b98da3f8',
 'early_source.log':'349a2466230e3ef54e3279c88cbd93395f27ed385ed8775def81b9914765a126',
 'late_source.log':'860901190d4b039f5f98138a26e2ec2bcd9c920ac9e1f538a67d6a004d8a316e',
}
for p,h in pins.items():assert sha256(Path(p).read_bytes()).hexdigest()==h
d=list(map(F,['0','1/200','1/100','7/400','1/40','1/26']))
t0,t1=F(3,8),F(19,50)
C=list(map(F,['38/31','7581/6219','3781/3119','15067/12533','1501/1259']))
for v,c in zip(d,C):assert (2-v)*t1/(1-(1-v)*t1)==c
D=[]
for p,n in [('early',3),('late',2)]:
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
for p,a,b,mmin in [('early',F(0),F(7,400),F(69,10)),('late',F(7,400),F(1,26),F(349,100))]:
 s=Path(p+'_source.log').read_text().splitlines(); w=s[0].split()
 q0,q1=(2-b)*t0/(1+t0),(2-a)*t1/(1+t1)
 assert w[:4]==['source_Q_bounds',str(q0),str(q1),'corner_lower']
 C0,L,M=map(F,(w[4],w[6],w[8]));assert C0-L==M>mmin
 assert s[-2:]==[f'PASS: strict moving positive witness on {p} scaled cell','EXIT 0']
 assert F(7,4)/b>=45 and q1<1
print('PASS: exact five scaled density leaves and two moving-source panels, closed common seams and denominator caps.')
