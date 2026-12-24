import sys
from pathlib import Path
from fractions import Fraction as F
s=Path(sys.argv[1]).read_text().splitlines()
assert s[-2:]==['PASS: one finite lowest-b thin density cell','EXIT 0 TEE 0']
def v(k):
 rows=[F(l[len(k):]) for l in s if l.startswith(k)]
 assert len(rows)==1
 return rows[0]
for k in ('BC lower ','AC+BC/2 lower ','left slope signed lower ','right slope signed lower '):assert v(k)>0
for k in ('left height upper ','right height upper ','endpoint primitive upper '):assert v(k)<0
m=next(l.split() for l in s if l.startswith('P_upper '))
n=next(l.split() for l in s if l.startswith('RM_lower '))
assert m[0::2]==['P_upper','LM_lower','LM_margin'] and n[0::2]==['RM_lower','RM_margin']
p,l,dl,r,dr=map(F,(m[1],m[3],m[5],n[1],n[3]))
assert l-p==dl and r-p==dr
for x,i in [(p,39385),(dl,11267840),(dr,80974)]:
 assert F(i,10**10)<x<F(i+1,10**10)
print('PASS exact lowest-b thin density receipt; right margin >80974/10^10.')
