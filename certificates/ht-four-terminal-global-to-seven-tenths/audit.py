from fractions import Fraction as F
from pathlib import Path
from itertools import pairwise
lo,hi=F(17,25),F(7,10)
def lines(n):return Path(n+'.log').read_text().splitlines()
def values(s,k):return [F(l[len(k):]) for l in s if l.startswith(k)]
def signs(s,n,scaled=False,tilted=False,signed=False):
 for k in ['BC lower ',('AC+27*BC/50 lower ' if tilted else 'AC+BC/2 lower '),'left slope signed lower ','right slope signed lower ']:
  v=values(s,k);assert len(v)==n and min(v)>0,(k,n)
 keys=['left height_upper ','right height_upper '] if scaled else ['left height upper ','right height upper ']
 if not scaled and not signed:keys+=['endpoint primitive upper ']
 for k in keys:
  v=values(s,k);assert len(v)==n and max(v)<0,(k,n)
 if not scaled:
  primitive=values(s,'signed right primitive_mass lower ' if signed else 'right primitive_mass lower ');assert len(primitive)==n
  if not signed:assert min(primitive)>0
 ps=[l.split() for l in s if l.startswith('P_upper ')];rs=[l.split() for l in s if l.startswith(('RM_lower ','R_lower '))]
 assert len(ps)==len(rs)==n
 for p,r in zip(ps,rs):
  assert p[0::2]==['P_upper','LM_lower','LM_margin'] and r[2]=='RM_margin'
  P,L,LM,R,RM=map(F,(p[1],p[3],p[5],r[1],r[3]));assert P>=0 and L-P==LM>0 and R-P==RM>0
sd=[]
for name,n in [('scaled_early',3),('scaled_middle',1),('scaled_outer_first',2),('scaled_outer_tail',2)]:
 s=lines(name);assert s[-1].startswith('PASS:');signs(s,n,True)
 sd +=[tuple(map(F,l.split()[-4:])) for l in s if l.startswith('PASS: scaled density leaf ')]
de=list(map(F,['0','1/200','1/100','7/400','1/40','9/320','1/32','1/28','1/26']))
assert sd==[(a,b,lo,hi) for a,b in pairwise(de)]
fd=[]
selected=[('d0_finite_first',1),('d0_finite_low',3),('d0_finite_middlefirst',2),('d0_finite_middleprefix',6),('d0_finite_lastmiddle_prefix',2),
('d1_finite_lastmiddle_prefix',3),('d1_finite_lastmiddle',1),('d1_finite_high',4),('d2_finite_middleprefix',2),('d2_finite_lastmiddle_prefix',2),('d2_finite_high',1),('d2_finite_high_prefix',1),('d3_finite_high_prefix',1),('d3_finite_high',4),('d3_finite_high_tilted',12),('d4_finite_high_prefix',20),('d4_finite_high_tilted',4)]
for n,k in selected:
 s=lines(n);signs(s,k,tilted=True,signed=n.startswith(('d3_','d4_')))
 if n=='d0_finite_first':
  assert s[-1].startswith('PASS: one finite lowest-b density cell');fd.append((F(26,25),F(209,200),lo,hi))
 else:
  got=[tuple(map(F,l.split()[-4:])) for l in s if l.startswith('PASS: finite thin density leaf ')]
  assert len(got)==k;fd+=got
assert len(fd)==len(set(fd))==69
assert all(F(26,25)<=a<b<=F(6,5) and lo<=c<d<=hi for a,b,c,d in fd)
be=sorted({x for a,b,c,d in fd for x in (a,b)})
te=sorted({x for a,b,c,d in fd for x in (c,d)})
assert (be[0],be[-1],te[0],te[-1])==(F(26,25),F(6,5),lo,hi)
assert len(be)==18 and len(te)==9
assert all(sum(x<=a<b<=y and u<=c<d<=v for x,y,u,v in fd)==1 for a,b in pairwise(be) for c,d in pairwise(te))
assert all((1+1/b)*c/(1+c)>F(16,25) for a,b,c,d in fd)
cover=[]
for phase,n in [(18,10),(12,2)]:
 s=lines('source'+str(phase));assert s[-1].startswith('PASS:');p=[]
 for l in s:
  w=l.split()
  if w[:3]==[f'phase{phase}','b','leaf']:
   assert w[5:8]==['normalized','source','lower'];a,b,v=map(F,(w[3],w[4],w[8]));assert v>1;p.append((a,b))
 assert len(p)==n and (max(b for a,b in p) if phase==18 else min(a for a,b in p))==F(23,20)
 cover+=p
ce=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100','27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
assert sorted(cover)==list(pairwise(ce))
beta=lines('beta')
assert beta[0]=='TIME 7/10 beta 21/26 angular cap 12 norm rounded uppers [1, 1, 1, 1]'
assert beta[1:]==['phase 18 exact error numerator upper 22218986 over 1e9 PASS','phase 12 exact error numerator upper 47753 over 1e9 PASS']
se=lines('source_early');sl=lines('source_late')
assert sum(l.startswith('PASS: strict moving') for l in se)==1 and sum(l.startswith('PASS: strict moving') for l in sl)==10
expected_late=[]
for dl,dh in pairwise(list(map(F,['7/400','1/40','1/32','1/28','1/26']))):
 ds=(dl,dh) if dl<F(1,32) else (dl,(dl+dh)/2,dh)
 ts=(lo,hi) if dl<F(1,32) else (lo,F(69,100),hi)
 expected_late +=[(a,b,s,t) for a,b in pairwise(ds) for s,t in pairwise(ts)]
assert [tuple(map(F,l.split()[-4:])) for l in sl if l.startswith('begin physical delta leaf ')]==expected_late
assert [tuple(map(F,l.split()[-4:])) for l in se if l.startswith('begin physical delta leaf ')]==[(F(0),F(7,400),lo,hi)]
for l in se+sl:
 if l.startswith('source_Q_bounds '):
  w=l.split();assert w[3::2]==['corner_lower','loss_upper','source_margin']
  C,D,M=map(F,(w[4],w[6],w[8]));assert C-D==M>0
assert 1-1/ce[0]==de[-1]
print('PASS exact closed extension: 8 scaled densities, 69 finite densities, 11 scaled and 12 finite source cells; all 136 finite open atoms exactly once')
