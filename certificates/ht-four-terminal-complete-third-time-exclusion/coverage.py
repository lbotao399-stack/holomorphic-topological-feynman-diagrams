from fractions import Fraction as Q
from pathlib import Path
import re,sys
L=Path(sys.argv[1]).read_text().splitlines()
assert L.count('SOURCE_STAGE_OK')==L.count('DENSITY_STAGE_OK')==1
i,j=L.index('SOURCE_STAGE_OK'),L.index('DENSITY_STAGE_OK')
assert i>0 and j==len(L)-2
assert L[i-1]=='scaled third-time moving positive witness passes'
assert L[j-1]=='complete scaled endpoint all-real comparison passes'
m=re.fullmatch(r'EXIT 0 TEE 0 WALL_S (\d+)',L[-1])
assert m and int(m[1])<=110
source=[]
for row in L[:i-1]:
    if row.startswith('positive moving witness slab '):
        _,_,_,_,a,b,*_=row.split()
        source.append((Q(a),Q(b)))
q=list(map(Q,['.39','.42','.45','.475','.49','.50']))
assert source==list(zip(q,q[1:]))
got=[]
for row in L[i+1:j-1]:
    if row.startswith('verified scaled all-real third slab '):
        _,_,_,_,_,a,b,l,h=row.split()
        got.append(tuple(map(Q,(a,b,l,h))))
d=list(map(Q,['0','1/200','1/100','7/400','1/40','33/1040','1/26']))
t=list(map(Q,['1/4','7/24','1/3']))
assert sorted(got)==[(a,b,l,h) for a,b in zip(d,d[1:]) for l,h in zip(t,t[1:])]
print('Exact final scaled coverage: twelve closed leaves and five moving-source q panels.')
