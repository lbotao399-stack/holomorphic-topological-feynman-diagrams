from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
lo,hi=F(33,50),F(17,25)
def lines(s):return Path(s+'.log').read_text().splitlines()
def coeff(s,k):return [F(l[len(k):]) for l in s if l.startswith(k)]
def signs(s,n,scaled=False,tilted=False):
    names=['BC lower ',('AC+27*BC/50 lower ' if tilted else 'AC+BC/2 lower ')]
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
finite=[('finite_first',1),('finite_low',3),('finite_middlefirst',2),('finite_middleprefix',8),('finite_lastmiddle_prefix',7),('finite_lastmiddle',1),('finite_high_prefix',7),('finite_high',10),('finite_high_tilted',3)]
for name,n in finite:
    s=lines(name)
    assert s[-1].startswith('PASS:')
    signs(s,n,tilted=name.endswith('tilted'))
    if name=='finite_first':
        assert s[-1]=='PASS: one finite lowest-b density cell through 17/25'
        fd.append((F(26,25),F(209,200),lo,hi))
    else:
        fd += [tuple(map(F,l.split()[-4:])) for l in s if l.startswith('PASS: finite thin density leaf ')]
edges=list(map(F,['26/25','209/200','21/20','211/200','53/50','107/100','27/25','109/100','11/10','9/8','23/20','47/40','6/5']))
expected=[]
ts=[lo,F(133,200),F(67,100),F(27,40),hi]
for i,(a,b) in enumerate(pairwise(edges)):
    if i<4:
        expected.append((a,b,lo,hi))
    elif i==4:
        expected.extend([(a,b,lo,F(67,100)),(a,b,F(67,100),hi)])
    elif i in (7,11):
        pivot=F(219,200) if i==7 else F(19,16)
        for j,k in pairwise([a,pivot,b]):
            for p,q in pairwise(ts):expected.append((j,k,p,q))
    else:
        for p,q in pairwise(ts):expected.append((a,b,p,q))
assert sorted(fd)==sorted(expected) and len(fd)==42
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
assert be[0]=='TIME 17/25 beta 289/364 angular cap 11 norm rounded uppers [1, 1, 1, 1]'
assert be[1:] == ['phase 18 exact error numerator upper 2602394 over 1e9 PASS','phase 12 exact error numerator upper 5594 over 1e9 PASS']
pf=[F(line.split()[-1]) for n,_ in finite for line in lines(n) if line.startswith('right primitive_mass lower ')]
assert len(pf)==42 and min(pf)>0
se=lines('source_early');sl=lines('source_late')
assert sum(l.startswith('PASS: strict moving') for l in se)==1
assert sum(l.startswith('PASS: strict moving') for l in sl)==10
expected_late=[]
for dl,dh in pairwise(list(map(F,['7/400','1/40','1/32','1/28','1/26']))):
    ds=(dl,dh) if dl<F(1,32) else (dl,(dl+dh)/2,dh)
    ts=(lo,hi) if dl<F(1,32) else (lo,F(67,100),hi)
    expected_late += [(a,b,s,t) for a,b in pairwise(ds) for s,t in pairwise(ts)]
assert [tuple(map(F,l.split()[-4:])) for l in sl if l.startswith('begin physical delta leaf ')]==expected_late
for l in se+sl:
    if l.startswith('source_Q_bounds '):
        w=l.split()
        assert w[3::2]==['corner_lower','loss_upper','source_margin']
        C,D,M=map(F,(w[4],w[6],w[8]));assert C-D==M>0
assert 1-1/edges[0]==de[-1]
print('PASS exact closed extension cover: 8 scaled density, 42 finite density, 11 scaled source, and 12 finite source rectangles.')
