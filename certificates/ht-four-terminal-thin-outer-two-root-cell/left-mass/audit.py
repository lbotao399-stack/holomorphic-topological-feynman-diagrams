from fractions import Fraction as F
from pathlib import Path
import sys
s=Path(sys.argv[1]).read_text().splitlines()
assert s[1:]==['PASS: compact left mass exceeds inherited positive mass cap','EXIT 0 TEE 0']
k,l,kp,p,km,m=s[0].split()
assert (k,kp,km)==('left_subset_lower','P_cap','margin_lower')
l,p,m=map(F,(l,p,m))
assert m==l-p and p==F(10261,10**6)
assert F(227565,10**6)<l<F(227566,10**6)
assert F(217304,10**6)<m<F(217305,10**6)
print('Exact left subset mass exceeds audited positive cap by >217304/1000000.')
