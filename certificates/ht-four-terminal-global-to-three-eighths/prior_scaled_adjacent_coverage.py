from fractions import Fraction as Q
from pathlib import Path
import re,sys
L=Path(sys.argv[1]).read_text().splitlines()
assert L.count('SOURCE_STAGE_OK')==L.count('DENSITY_STAGE_OK')==1
di,si=L.index('DENSITY_STAGE_OK'),L.index('SOURCE_STAGE_OK')
assert 0<di<si==len(L)-2
assert L[si-1]=='adjacent scaled three-eighths moving positive witness passes'
leaves=[]
for r in L[:di]:
    if r.startswith('verified scaled three-eighths density leaf '):
        _,_,_,_,_,a,b,t,u=r.split()
        leaves.append(tuple(map(Q,(a,b,t,u))))
assert leaves==[(Q(1,200),Q(1,100),Q(1,3),Q(3,8)),
                (Q(1,100),Q(7,400),Q(1,3),Q(3,8))]
m=re.fullmatch(r'EXIT 0 TEE 0 WALL_S (\d+)',L[-1])
assert m and int(m[1])<=65
source=[]
for r in L[di+1:si-1]:
    if r.startswith('positive moving witness slab '):
        _,_,_,_,a,b,*_=r.split()
        source.append((Q(a),Q(b)))
q=list(map(Q,['793/1600','13/25','107/200','6/11']))
assert source==list(zip(q,q[1:]))
print('Exact two adjacent density patches and three moving witness panels verified.')
