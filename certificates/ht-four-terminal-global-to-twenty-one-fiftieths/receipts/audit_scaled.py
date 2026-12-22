from pathlib import Path
from fractions import Fraction as F
from hashlib import sha256
from itertools import pairwise
pins={
 'early_density.log':'6d40a7800110bce7711381b41b13f748b1cb8ae6f58ded2163034ce7eda39f64',
 'late_density.log':'6581abcb6126f785389e38ac28064aeca575727f240b0fc24a43aab2953903ee',
 'outer_split_density.log':'0b3616de406ecffef2226fcf464f2ba032a4f0c7f7bbe087d6e2a2034f36ae95',
 'early_source.log':'f54892fe050af54fa47bb564af3142bcc75f9f827f1303f542425a6910b6991e',
 'late_source.log':'1230e637f2697f322eebaf5eee084348c30214364015a507df9ffb80d00fab84',
}
for p,h in pins.items():assert sha256(Path(p).read_bytes()).hexdigest()==h
d=list(map(F,['0','1/200','1/100','7/400','1/40','1/32','1/26']))
t0,t1=F(2,5),F(21,50)
C=list(map(F,['42/29','8379/5821','4179/2921','16653/11747','1659/1181','1323/949']))
for v,c in zip(d,C):assert (2-v)*t1/(1-(1-v)*t1)==c
D=[]
for p,n in [('early',3),('late',1),('outer_split',2)]:
 s=Path(p+'_density.log').read_text().splitlines()
 if p=='late':
  assert s[-1]=='EXIT 1 TEE 0'
  failed=s.index('begin scaled delta leaf 1/40 1/26')
  unpassed=s[failed:-1]
  assert len(unpassed)==7
  assert unpassed[-1].startswith('right height_upper ') and F(unpassed[-1].split()[-1])>0
  assert not any('mass' in l or l.startswith('PASS:') for l in unpassed)
  s=s[:failed]
 else:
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
for p,a,b,mmin in [('early',F(0),F(7,400),F(239,50)),('late',F(7,400),F(1,26),F(167,100))]:
 s=Path(p+'_source.log').read_text().splitlines(); w=s[0].split()
 q0,q1=(2-b)*t0/(1+t0),(2-a)*t1/(1+t1)
 assert w[:4]==['source_Q_bounds',str(q0),str(q1),'corner_lower']
 C0,L,M=map(F,(w[4],w[6],w[8]));assert C0-L==M>mmin
 assert s[-2:]==[f'PASS: strict moving positive witness on {p} scaled cell','EXIT=0']
 assert F(7,4)/b>=45 and q1<1
print('PASS: exact six scaled density leaves and two moving-source panels, closed common seams and denominator caps.')
