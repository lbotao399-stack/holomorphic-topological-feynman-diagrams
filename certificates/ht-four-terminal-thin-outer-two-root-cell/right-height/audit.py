from fractions import Fraction as F
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text()
def p(k):
 rows=[line.strip().split(None,1)[1] for line in s.splitlines() if line.strip().startswith(k+' ')]
 assert len(rows)==1
 return F(rows[0])
m,n=p('margin_lower'),p('negative_abs_upper')
assert m == -(p('P_upper') + p('B_weighted_upper'))
assert F(22683,10**6)<m<F(22684,10**6)
assert F(310873,10**6)<n<F(310874,10**6)
h=F(1,3)+F(1,3000)
c=2*h/(1-h)-1
assert c==F(3,1999)
transport=c*F(1,26)*F(11,10)/2
assert transport==F(33,1039480)
loss=F(371,200000)+transport*n
assert loss<F(1865,10**6) and m-loss>F(20818,10**6)
assert s.splitlines()[-2:]==['certified robust right fence on selected delta cell','EXIT 0 TEE 0']
print('PASS: right-fence height upper bound is below -20818/1000000.')
