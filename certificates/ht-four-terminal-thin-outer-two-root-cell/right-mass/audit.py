from fractions import Fraction as F
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text().splitlines()
assert len(s)==3
assert s[1:]==['PASS: right endpoint mass exceeds possible positive mass','EXIT 0 TEE 0']
k,p,kr,r,km,m=s[0].split()
assert (k,kr,km)==('P_upper','R_lower','margin_lower')
p,r,m=map(F,(p,r,m))
assert m==r-p
for v,l,h in [(p,10260,10261),(r,45717,45718),(m,35456,35457)]:
 assert F(l,10**6)<v<F(h,10**6)
print('Exact one-cell audit: right margin >35456/1000000; P upper <10261/1000000.')
