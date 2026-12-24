"""Exact normalized angular moments and whole upper replacement."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

assert sha256(Path(__file__).with_name("EXACT_STAR_NORM.md").read_bytes()).hexdigest()==(
    "9884f3a74981e84765b08c98f210d6587baa51b8cf899a11823b6ce18650b378")
assert sha256(Path(__file__).with_name("verify_k3_score_shape.py").read_bytes()).hexdigest()==(
    "95483a4cf64f3cbec341b0220654dfafc0c5d94df73ff8f767e1eba607c0ede8")
def partial(poly,a,b,ell=0):
    return sum(v*(b**(k+ell+1)-a**(k+ell+1))/(k+ell+1) for k,v in poly.items())

base={0:1,2:5,4:-5,6:-1}
poly={}
for i,x in base.items():
    for j,y in ((0,F(1,4)),(2,F(1,2)),(4,F(1,4))):
        poly[i+j]=poly.get(i+j,F(0))+x*y
mass=partial(poly,F(0),F(1))
assert mass/partial(base,F(0),F(1))==F(76,165)
weights={}
for i in range(4):
    a,b=F(i,4),F(i+1,4)
    ql,qh=1-b*b,1-a*a
    J=partial(poly,a,b)/mass
    Q=J-partial(poly,a,b,2)/mass
    wl,wh=(qh*J-Q)/(qh-ql),(Q-ql*J)/(qh-ql)
    assert wl>0 and wh>0
    weights[ql]=weights.get(ql,F(0))+wl
    weights[qh]=weights.get(qh,F(0))+wh
assert sum(weights.values())==1

X=F(1773,1000)*F(45,112)*F(22,7)
scale=F(".8053")*F(4,9)*F(76,165)
def mode(k,b):
    return scale*F(9,32)*F(8,15)*X/120*(k+1)**5*(
        F(40,(2*k+1)*(2*k+3))/b**6*(2*b+1)/(2*b+7)
        + F(60,2*k+1)/b**7*(2*b+1)/(2*b+8))
w=[F(1,16) if i in (0,8) else F(1,8) for i in range(9)]
coeff=[sum(w[i]*w[j] for i in range(9) for j in range(9) if i+j==z) for z in range(17)]
assert sum(coeff)==1
def B(k,s):
    return sum(c*mode(k,F(k)-F(1,2)+s+F(i,32)) for i,c in enumerate(coeff))

gains=[]
for k in range(3,256):
    old=B(k,F(0))
    new=(old+sum(wq*B(k,q) for q,wq in weights.items()))/2
    assert 0<new<old
    gains.append(old-new)
gain=sum(gains)
assert F(".00096447")<gain<F(".00096448")
assert 0<F(".008961")-gain<F(".007997")
print("k3..6, k7..255, total savings:", *(float(x) for x in (*gains[:4],sum(gains[4:]),gain)))
print("new outgoing upper diagnostic:",float(F(".008961")-gain))
