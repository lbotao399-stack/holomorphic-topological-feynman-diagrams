from fractions import Fraction as F
def P(r):return r**5-r**4-r-1
lo,hi=F(1497,1000),F(749,500)
assert P(lo)<0<P(hi)
r=F(3,2)
assert P(r)==F(1,32)
assert r-1/r+(r*r-r)/(r**3+1)==F(211,210)
# Exact denominator clearing: at any rational r>1, these rearrangements agree.
for r in (F(6,5), F(7,5), lo, hi,F(3,2),F(7,4)):
    assert (r-1/r+(r*r-r)/(r**3+1)-1)*r*(r**3+1)==P(r)
print('balanced sharp threshold scalar bracket: 1497/1000 < r* < 749/500')
