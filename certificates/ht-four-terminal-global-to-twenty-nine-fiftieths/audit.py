from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
lo,hi=F(14,25),F(29,50)
def lines(s):return Path(s+'.log').read_text().splitlines()
def coeff(s,k):return [F(l[len(k):]) for l in s if l.startswith(k)]
def signs(s,n,scaled=False):
    names=['BC lower ','AC+BC/2 lower ']
    for k in names+['left slope signed lower ','right slope signed lower ']:
        v=coeff(s,k);assert len(v)==n and min(v)>0,(k,n,v[:2])
    for k in (['left height_upper ','right height_upper '] if scaled else ['left height upper ','right height upper ','endpoint primitive upper ']):
        v=coeff(s,k);assert len(v)==n and max(v)<0,(k,n,v[:2])
    ps=[l.split() for l in s if l.startswith('P_upper ')]
    rs=[l.split() for l in s if l.startswith(('RM_lower ','R_lower '))]
    assert len(ps)==len(rs)==n
    for p,r in zip(ps,rs):
        assert p[0::2]==['P_upper','LM_lower','LM_margin'] and r[2]=='RM_margin'
        P,L,LM,R,RM=map(F,(p[1],p[3],p[5],r[1],r[3]))
        assert P>=0 and L-P==LM>0 and R-P==RM>0
sd=[]
for name,n in [('scaled_early',3),('scaled_middle',1),('scaled_outer_first',2),('scaled_outer_tail',2)]:
    s=lines(name)
    assert s[-1].startswith('PASS:')
    signs(s,n,True)
    sd += [tuple(map(F,l.split()[-4:])) for l in s if l.startswith('PASS: scaled density leaf ')]
de=list(map(F,['0','1/200','1/100','7/400','1/40','9/320','1/32','1/28','1/26']))
assert sd==[(a,b,lo,hi) for a,b in pairwise(de)]
fd=[]
for name,n in [('finite_first',1),('finite_low',3),('finite_middlefirst',1),('finite_middleprefix',5),('finite_lastmiddle',4),('finite_high',4)]:
    s=lines(name)
    assert s[-1].startswith('PASS:')
    signs(s,n)
    if name=='finite_first':
        assert s[-1]=='PASS: one finite lowest-b density cell to 29/50'
        fd.append((F(26,25),F(209,200),lo,hi))
    else:
        fd += [tuple(map(F,l.split()[-4:])) for l in s if l.startswith('PASS: finite thin density leaf ')]
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100','27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
expected=[]
for i,(a,b) in enumerate(pairwise(edges)):
    ts=[lo,hi] if i not in (5,6,7) else [lo,F(57,100),hi]
    for c,d in pairwise(ts):
        if (i,c)==(7,F(57,100)):
            for j,k in pairwise([a,F(219,200),b]):
                for p,q in pairwise([c,F(23,40),d]):expected.append((j,k,p,q))
        else: expected.append((a,b,c,d))
assert sorted(fd)==sorted(expected) and len(fd)==18
cover=[]
for phase,n in [(18,10),(12,2)]:
    s=lines('source'+str(phase));assert s[-1].startswith('PASS:')
    p=[]
    for l in s:
        w=l.split()
        if w[:3]==[f'phase{phase}','b','leaf']:
            assert w[5:8]==['normalized','source','lower']
            a,b,v=map(F,(w[3],w[4],w[8]));assert v>1
            p.append((a,b))
    assert len(p)==n
    assert (max(b for a,b in p) if phase==18 else min(a for a,b in p))==F(23,20)
    cover+=p
assert sorted(cover)==list(pairwise(edges))
be=lines('beta')
assert [int(x.split()[-3]) for x in be]==[70853,83]
assert all(F(x.split()[-3]+'/'+x.split()[-1])<1 for x in be)
se=lines('source_early');sl=lines('source_late')
assert sum(l.startswith('PASS: strict moving') for l in se)==1
assert sum(l.startswith('PASS: strict moving') for l in sl)==4
assert [tuple(map(F,l.split()[-4:])) for l in sl if l.startswith('begin physical delta leaf ')]==[(a,b,lo,hi) for a,b in pairwise(list(map(F,['7/400','1/40','1/32','1/28','1/26'])))]
for l in se+sl:
    if l.startswith('source_Q_bounds '):
        w=l.split()
        assert w[3::2]==['corner_lower','loss_upper','source_margin']
        C,D,M=map(F,(w[4],w[6],w[8]));assert C-D==M>0
assert 1-1/edges[0]==de[-1]
print('PASS exact closed extension cover: 8 scaled density, 18 finite density, 5 scaled source, and 12 finite source rectangles.')
