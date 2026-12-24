import json, sys
from fractions import Fraction as F
data=json.load(open(sys.argv[1]))
B=[tuple(map(F,s)) for s in data["newton"]]
assert len(B)==8 and all(l<h for l,h in B)
assert all(l>0 for l,h in B[:2]) and all(h<0 for l,h in B[2:])
def at(r):
    w=F(1)
    lo=hi=F(0)
    for k,(l,h) in enumerate(B):
        assert w>=0
        lo+=l*w; hi+=h*w
        w*=F(r-1-k,k+1)
    return lo,hi
for r,sign in [(358,1),(359,-1),(F(1794,5),1),(F(3589,10),-1)]:
    lo,hi=at(r)
    assert [lo,hi]==list(map(F,data["brackets"][str(r)]))
    assert lo>0 if sign>0 else hi<0
print("Exact interval checks passed. With the monotone Newton quotient lemma: no positive integer root.")
