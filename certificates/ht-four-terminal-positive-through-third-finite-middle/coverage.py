from fractions import Fraction as Q
from pathlib import Path
import re,sys
L=Path(sys.argv[1]).read_text().splitlines()
assert L.count('SOURCE_STAGE_OK')==L.count('DENSITY_STAGE_OK')==1
i,j=L.index('SOURCE_STAGE_OK'),L.index('DENSITY_STAGE_OK')
assert i>0 and j==len(L)-2
assert L[i-1]=='finite-middle third-time source witness passes'
assert L[j-1]=='complete finite-middle endpoint comparison passes'
m=re.fullmatch(r'EXIT 0 TEE 0 WALL_S (\d+)',L[-1])
assert m and int(m[1])<=95
got=[]
for row in L[i+1:j-1]:
    if row.startswith('verified right finite-middle slab '):
        _,_,_,_,a,b,l,h=row.split()
        a,b,l,h=map(Q,(a,b,l,h))
        assert (l,h)==(Q(1,4),Q(1,3))
        got.append((a,b))
edges=list(map(Q,['1.04','1.045','1.05','1.055','1.06','1.07','1.08','1.09','1.10']))
assert sorted(got)==list(zip(edges,edges[1:]))
print('Exact finite middle coverage: eight full third-time leaves, no overlaps in interiors.')
