import json
from pathlib import Path
from fractions import Fraction as F
from collections import defaultdict
A=json.loads(Path('phase_inputs.json').read_text())
rows=A['rows'];assert len(rows)==8
def plus(*terms):
    d=defaultdict(F)
    for fac,form in terms:
        for k,v in form.items():d[k]+=fac*F(v)
    return {k:v for k,v in d.items() if v}
def ev(row,t):return plus(*((t**j,q) for j,q in enumerate(row)))
for k,row in enumerate(rows):
    assert len(row)==8-k and plus((1,row[0]))=={f'A{k}':F(1)}
    if k<7:assert plus((1,row[1]))==plus((1,{f'B{k}':1}),(-F(k*(k-1),12),{f'A{k}':1}))
    if k<2:assert plus((1,row[2]))=={f'T{k}':F(1)}
    for r in range(1,(4 if k<2 else max(0,6-k))+1):assert ev(row,F(1,r))=={f'C{r}_{k}':F(1)}
    if k==0:
        assert ev(row,F(1,5))=={'O5':F(1)}
        assert all('T1' not in q and 'J' not in q for q in row)
    assert not any(v.startswith('N') for q in row for v in q)
print('Exact Hermite identities and active primitive correlations PASS')
