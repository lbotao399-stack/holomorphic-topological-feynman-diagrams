from fractions import Fraction as Q
from pathlib import Path
import re,sys
lines=Path(sys.argv[1]).read_text().splitlines()
i=lines.index('SOURCE_STAGE_OK'); j=lines.index('DENSITY_STAGE_OK')
assert lines.count('SOURCE_STAGE_OK')==lines.count('DENSITY_STAGE_OK')==1
assert i>0 and j==len(lines)-2
assert lines[i-1]=='negative patch origin derivative guard passes'

assert lines[j-1]=='complete middle negative phase group passes'
m=re.fullmatch(r'EXIT 0 TEE 0 WALL_S (\d+)',lines[-1])
assert m and int(m[1])<=110
bs=list(map(Q,['1.04','1.06','1.08','1.10']))
T0,T1=Q(1,4),Q(1,3)
D=[]
for row in lines[i+1:j-1]:
    if row.startswith('certified nonpositive phase density slab '):
        _,_,_,_,_,bl,bh,tl,th,*_=row.split()
        bl,bh,tl,th=map(Q,(bl,bh,tl,th))
        hits=[(a,b) for a,b in zip(bs,bs[1:]) if a<=bl<bh<=b]
        assert len(hits)==1
        a,b=hits[0]
        assert bh-bl in (b-a,(b-a)/2) and ((bl-a)/(bh-bl)).denominator==1
        assert T0<=tl<th<=T1 and th-tl in (T1-T0,(T1-T0)/2)
        assert ((tl-T0)/(th-tl)).denominator==1
        D.append((bl,bh,tl,th))
bounds=sorted({p for bl,bh,_,_ in D for p in (bl,bh)})
assert bounds[0]==bs[0] and bounds[-1]==bs[-1] and all(b in bounds for b in bs)
for a,b in zip(bounds,bounds[1:]):
    p=T0
    for l,h in sorted((tl,th) for bl,bh,tl,th in D if bl<=a<b<=bh):
        assert p==l<h
        p=h
    assert p==T1
print('Verified exact middle negative phase cover, no leaf interior overlap:',len(D),'leaves.')
