import sys
from fractions import Fraction as F
from pathlib import Path
s=Path(sys.argv[1]).read_text().splitlines()
assert s[-1]=='PASS: one finite lowest-b density cell to 17/50'
for k,sgn in [('BC lower ',1),('AC+BC/2 lower ',1),('left slope signed lower ',1),
 ('right slope signed lower ',1),('left height upper ',-1),
 ('right height upper ',-1),('endpoint primitive upper ',-1)]:
 xs=[F(l[len(k):]) for l in s if l.startswith(k)]
 assert len(xs)==1 and sgn*xs[0]>0
a=next(l.split() for l in s if l.startswith('P_upper '))
b=next(l.split() for l in s if l.startswith('RM_lower '))
assert a[0::2]==['P_upper','LM_lower','LM_margin'] and b[0::2]==['RM_lower','RM_margin']
p,l,dl,r,dr=map(F,(a[1],a[3],a[5],b[1],b[3]))
assert l-p==dl>0 and r-p==dr>0
for k,x in [('P',p),('left margin',dl),('right margin',dr)]:
 q=x*10**10; m=q.numerator//q.denominator
 print(k,'in',m,m+1,'units of 1e-10')
print('PASS: exact scoped density receipt, not a source proof.')
