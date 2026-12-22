from fractions import Fraction as Q
from pathlib import Path
import re,sys
L=Path(sys.argv[1]).read_text().splitlines()
assert L.count('SOURCE_STAGE_OK')==L.count('DENSITY_STAGE_OK')==1
di,si=L.index('DENSITY_STAGE_OK'),L.index('SOURCE_STAGE_OK')
assert 0<di<si==len(L)-2
assert L[si-1]=='scaled three-eighths moving positive witness passes'
assert L[di-1]=='verified scaled three-eighths density leaf 0 1/200 1/3 3/8'
m=re.fullmatch(r'EXIT 0 TEE 0 WALL_S (\d+)',L[-1])
assert m and int(m[1])<=65
source=[]
for r in L[di+1:si-1]:
    if r.startswith('positive moving witness slab '):
        _,_,_,_,a,b,*_=r.split()
        source.append((Q(a),Q(b)))
q=list(map(Q,['399/800','13/25','107/200','6/11']))
assert source==list(zip(q,q[1:]))
print('Exact single density patch and three moving witness panels verified.')
