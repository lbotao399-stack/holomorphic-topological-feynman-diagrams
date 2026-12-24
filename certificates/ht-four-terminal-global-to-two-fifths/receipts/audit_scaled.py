from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
pins={
 'early_density.log':'45cc244ba51053d39be2baad69781059bf9edf025afaafe1acbb04e204eae81f',
 'late_density.log':'bacf925d17bb19355e4972fc274f672451baa885a510db2bec5da4c640373243',
 'early_source.log':'170773781c883689fa6b7f33b2f61773d1d50ffe739d367f9e742d456b509a15',
 'late_source.log':'1e69fbea26130a95932da736131bc8459f771fce01022055cd6567ecffdc53df',
}
for p,h in pins.items():assert sha256(Path(p).read_bytes()).hexdigest()==h
d=list(map(F,['0','1/200','1/100','7/400','1/40','1/26']))
t0,t1=F(39,100),F(2,5)
C=list(map(F,['4/3','57/43','199/151','793/607','79/61']))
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
for p,a,b,mmin in [('early',F(0),F(7,400),F(29,5)),('late',F(7,400),F(1,26),F(66,25))]:
 s=Path(p+'_source.log').read_text().splitlines(); w=s[0].split()
 q0,q1=(2-b)*t0/(1+t0),(2-a)*t1/(1+t1)
 assert w[:4]==['source_Q_bounds',str(q0),str(q1),'corner_lower']
 C0,L,M=map(F,(w[4],w[6],w[8]));assert C0-L==M>mmin
 assert s[-2:]==[f'PASS: strict moving positive witness on {p} scaled cell','EXIT=0']
 assert F(7,4)/b>=45 and q1<1
print('PASS: exact five scaled density leaves and two moving-source panels, closed common seams and denominator caps.')
