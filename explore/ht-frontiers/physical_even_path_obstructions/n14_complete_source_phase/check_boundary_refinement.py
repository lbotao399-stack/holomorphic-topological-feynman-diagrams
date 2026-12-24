"""Independent directed checks on narrower fourteen-loop boundary brackets."""
from runpy import run_path
from pathlib import Path
from fractions import Fraction as F
D=run_path(str(Path(__file__).resolve().parent/'unit_gauge.py'))
a,sign=D['a'],D['sign']
for y,z in zip(('.00231445','.00231803','6.59954','6.91817'),(-1,1,1,-1)):
 v=a(F(0),F(y))
 assert sign(v)==z
 print('directed boundary sign:',y,z,[float(x) for x in v])
v=a(F(1000,3),F(1))
assert F('-1.3450e18')<v[0]<=v[1]<F('-1.2995e18')
print('A(1000/3,1) in [-1.3450e18,-1.2995e18] in stripped scaling')
