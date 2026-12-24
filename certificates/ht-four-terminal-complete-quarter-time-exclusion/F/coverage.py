from fractions import Fraction as Q
from pathlib import Path
import re,sys

lines=Path(sys.argv[1]).read_text().splitlines()
assert lines.count('SOURCE_STAGE_OK')==lines.count('DENSITY_STAGE_OK')==1
i,j=lines.index('SOURCE_STAGE_OK'),lines.index('DENSITY_STAGE_OK')
assert i>0 and j==len(lines)-2 and lines[i-1]=='full right finite slit source witness passes'
assert lines[j-1]=='complete right finite slit through t=1/4'
m=re.fullmatch(r'EXIT 0 TEE 0 WALL_S (\d+)',lines[-1])
assert m and int(m[1])<=150
D=[]
bs=list(map(Q,['1.10','1.12','1.14','1.16','1.18']))
t0,t1=Q(2,25),Q(1,4)
for row in lines[i+1:j-1]:
    if row.startswith('certified right finite slab '):
        _,_,_,_,bl,bh,tl,th,lo,hi,*_=row.split()
        bl,bh,tl,th,lo,hi=map(Q,(bl,bh,tl,th,lo,hi))
        assert bs[0]<=bl<bh<=bs[-1] and t0<=tl<th<=t1 and lo<hi
        parents=[(a,b) for a,b in zip(bs,bs[1:]) if a<=bl<bh<=b]
        assert len(parents)==1
        a,b=parents[0]; bb=b-a;tt=t1-t0
        assert bh-bl in (bb,bb/2) and ((bl-a)/(bh-bl)).denominator==1
        assert th-tl in (tt,tt/2,tt/4,tt/8) and ((tl-t0)/(th-tl)).denominator==1
        D.append((bl,bh,tl,th))
bounds=sorted({p for bl,bh,_,_ in D for p in (bl,bh)})
assert bounds[0]==bs[0] and bounds[-1]==bs[-1] and all(b in bounds for b in bs)
for a,b in zip(bounds,bounds[1:]):
    pos=t0
    for l,h in sorted((tl,th) for bl,bh,tl,th in D if bl<=a<b<=bh):
        assert l==pos<h
        pos=h
    assert pos==t1
print('Exact paired rectangle coverage without interior overlap:',len(D),'leaves')
print('b in [11/10,59/50], t in [2/25,1/4], passed and source guard present.')
