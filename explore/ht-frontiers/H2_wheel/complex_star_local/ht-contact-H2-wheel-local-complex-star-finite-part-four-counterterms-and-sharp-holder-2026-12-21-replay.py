#!/usr/bin/env python3
from fractions import Fraction as F
from itertools import product
terms=[]
for m,n in product(range(4),repeat=2):
    if m+n>3: continue
    lam=F(m+n)-F(7,2)
    freq=F(m-n)-F(11,2)
    ang=F(2*(-1 if (m-n)%2 else 1))/freq
    terms.append((m,n,lam,ang,-ang/lam))
assert sorted({row[2] for row in terms})==[F(-7,2),F(-5,2),F(-3,2),F(-1,2)]
assert terms[0]==(0,0,F(-7,2),F(-4,11),F(-8,77))
assert F(7,2)-F(11,2)+1==-1
print('ten transverse monomial jets, four power counterterms, leading -8/77, sharp critical log weight -4/11')
