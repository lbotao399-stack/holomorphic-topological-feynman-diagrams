"""Cold exact samples from both q15 direct contexts."""
import k5_q7 as base
from k5_q15_geometry import enumeration,direct_kind,INC

import random
from fractions import Fraction as F
base.q=F(15,2)
R=enumeration(15)
rng=random.Random(150613)
for kind in ("zero","num"):
    A=[a for a in R if direct_kind(a,15) and direct_kind(a,15)[0]==kind]
    # Include largest completion deficit and endpoints of a lex range.
    extreme=lambda a:max(sum(a[j] for j in inc)-15 for inc in INC)
    samples={min(A),max(A),max(A,key=extreme),*rng.sample(A,12)}
    out=[]
    for a in sorted(samples):
        tag,pair=base.direct(a)
        assert tag==direct_kind(a,15)
        out.append((a,pair))
    def atan(z):
        x=sum((-1)**j*z**(2*j+1)/(2*j+1) for j in range(20))
        return x,x+z**41/41
    a,b=atan(F(1,5));c,d=atan(F(1,239))
    lo,hi=(16*a-4*d)**2,(16*b-4*c)**2
    assert all(x+lo*y>0 and x+hi*y>0 for _,(x,y) in out)
    print("new direct samples",kind,len(out),"all exact Laurent and Machin-positive",flush=True)
    print("example",out[0],flush=True)
