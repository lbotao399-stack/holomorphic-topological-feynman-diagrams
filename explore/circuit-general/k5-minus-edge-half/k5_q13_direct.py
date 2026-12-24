"""Evaluate all admitted K5 q=13/2 direct rows and check their positivity."""
from collections import Counter
from fractions import Fraction as F
import k5_q7 as base
from k5_orderly_enum import representatives
from k5_q13_span_rank import direct_context

def atan_bounds(x):
    lower=sum((-1)**j*x**(2*j+1)/(2*j+1) for j in range(20))
    return lower,lower+x**41/41

a,b=atan_bounds(F(1,5))
c,d=atan_bounds(F(1,239))
lo,hi=(16*a-4*d)**2,(16*b-4*c)**2

q=F(13,2)
base.q=q
result=Counter()
reps=dict(representatives(q))
assert len(reps)==17979 and sum(reps.values())==2061390
for a in sorted(reps):
    val=base.direct(a)
    assert (val is not None)==direct_context(a,q,1)
    if val is not None:
        context,(x,y)=val
        assert x+lo*y>0 and x+hi*y>0
        result[context[0]]+=1
assert result=={"zero":5866,"num":4032},result
print("direct and Machin-positive",result)
