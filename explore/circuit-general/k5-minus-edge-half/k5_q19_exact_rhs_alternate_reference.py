#!/usr/bin/env python3
"""Cold exact alternate-reference controls for three q19 direct RHS inputs."""
from fractions import Fraction as F
from k5_q15_geometry import INC,converges
from k5_nonpositive_deficit_examples import calculate
D={"1189928892":(F(-879307,456340275200),F(15393005199,76561193665298432)),
   "1279838919":(F(-759318019301,1208683844547379200),F(2045298739,31525197391593472)),
   "2278828992":(F(-3257417,55244016844800),F(48181071653,8038925334856335360))}
for name,expected in D.items():
    a=tuple(map(int,name))
    assert converges(a,19)
    ds=tuple(sum(a[i] for i in I)-19 for I in INC)
    w=ds.index(0)
    got=calculate(a,2,w,0,19)
    assert got==expected
    print("independent alternative reference",name,2,w,got)
