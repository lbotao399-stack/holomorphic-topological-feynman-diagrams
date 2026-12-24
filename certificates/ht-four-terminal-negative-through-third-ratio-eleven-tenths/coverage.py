from fractions import Fraction as Q
from pathlib import Path
import re,sys
lines=Path(sys.argv[1]).read_text().splitlines()
i=lines.index('SOURCE_STAGE_OK'); j=lines.index('DENSITY_STAGE_OK')
assert lines.count('SOURCE_STAGE_OK')==lines.count('DENSITY_STAGE_OK')==1
assert i>0 and j==len(lines)-2
assert lines[i-1]=='negative patch origin derivative guard passes'
assert lines[j-1]=='adjacent negative phase density patch passes'
m=re.fullmatch(r'EXIT 0 TEE 0 WALL_S (\d+)',lines[-1])
assert m and int(m[1])<=65
B=[Q(11,10),Q(9,8)]
D={k:[] for k in zip(B,B[1:])}
L,H=Q(1,4),Q(1,3)
for row in lines[i+1:j-1]:
    if row.startswith('certified nonpositive phase density slab '):
        _,_,_,_,_,bl,bh,tl,th,*_=row.split()
        D[(Q(bl),Q(bh))].append((Q(tl),Q(th)))
for _,v in sorted(D.items()):
    p=L
    for a,b in sorted(v):
        assert p==a<b and b-a in (H-L,(H-L)/2)
        assert ((a-L)/(b-a)).denominator==1
        p=b
    assert p==H
print('Verified exact bounded-parameter cover of adjacent negative-phase cell:',sum(map(len,D.values())),'leaves')
