from fractions import Fraction as Q
from pathlib import Path
import re,sys
L=Path(sys.argv[1]).read_text().splitlines()
assert L.count('SOURCE_STAGE_OK')==L.count('DENSITY_STAGE_OK')==1
i,j=L.index('SOURCE_STAGE_OK'),L.index('DENSITY_STAGE_OK')
assert i>0 and j==len(L)-2
assert L[i-1]=='adjacent middle third-time source witness passes'
assert L[j-1]=='both certified endpoint right masses exceed exact P caps'
m=re.fullmatch(r'EXIT 0 TEE 0 WALL_S (\d+)',L[-1])
assert m and int(m[1])<=70
T=[]
for row in L[i+1:j-1]:
    if row.startswith('verified endpoint right slab '):
        _,_,_,_,a,b,l,h,pc,*_=row.split()
        T.append(tuple(map(Q,(a,b,l,h,pc))))
assert T==[(Q(11,10),Q(9,8),Q(1,4),Q(1,3),Q(128,1250000)),
           (Q(9,8),Q(23,20),Q(1,4),Q(1,3),Q(463,5000000))]
print('Exact two-cell endpoint and positive-source validation passed; closed shared b/t faces.')
