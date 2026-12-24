"""Exact N=32 star moment and conservative outward ledger arithmetic."""
from fractions import Fraction as F
from math import comb
from hashlib import sha256
from pathlib import Path

def pinned(name, digest):
    p = Path(__file__).with_name(name)
    assert sha256(p.read_bytes()).hexdigest() == digest
    return p.read_text()

cold = pinned("STAR_OLD_MODE_READBACK.log", "5529e377ecfec4ccc74814748b05009cf57c2d0d5741b301bd17db51c4732fbb")
pinned("verify_k3_score_shape.py", "95483a4cf64f3cbec341b0220654dfafc0c5d94df73ff8f767e1eba607c0ede8")
pinned("verify_angular_jacobian_tail.py", "dc9ffc0ddcafa48e77039b33afbf0b662d2e0b5a3095c9aab22c9055707f3166")

mom = [F(1)]
for n in range(32):
    mom.append(mom[-1]*(n+4)*(n+F(3,2))/(n+3)**2)
assert mom[1] == F(2,3) and mom[2] == F(25,48)
B, coeff = F(1), F(3,4)
for ell in range(1,33):
    positive = sum((-1)**j*comb(ell,j)*mom[j] for j in range(ell+1))
    assert positive > 0 and coeff > 0
    B -= coeff*positive
    coeff *= (ell-F(3,4))/(ell+1)
assert 0 < B and B**2 < F(".8053")**3
rho = F(".8053")/F(".817")

line = next(row.split() for row in cold.splitlines() if row.startswith("true k1 "))
assert line[:2] == ["true","k1"] and line[4:6] == ["true","k2"]
floor1, floor2 = F(".0049006"), F(".0014197")
assert F(line[3])-F(".000000000001")-F(".000016001") > floor1
assert F(line[7])-F(".000000000001") > floor2

X = F(1773,1000)*F(45,112)*F(22,7)
s = F(817,1000)
sc = s*F(4,9)*F(76,165)
def radial(k,b):
    return F(9,32)*F(8,15)*X/120*(k+1)**5*(
        F(40,(2*k+1)*(2*k+3))/b**6*(2*b+1)/(2*b+7)
        + F(60,2*k+1)/b**7*(2*b+1)/(2*b+8))

w = [F(1,16) if i in (0,8) else F(1,8) for i in range(9)]
a = [sum(w[i]*w[j] for i in range(9) for j in range(9) if i+j==k) for k in range(17)]
def pos(k):
    return sc*sum(ai*radial(k,F(k)-F(1,2)+F(i,32)) for i,ai in enumerate(a))

floors = [F(v) for v in (".002098545",".000649077",".000277895",".000143285")]
assert all(pos(k)>floor for k,floor in zip(range(3,7),floors))
M = 256
far = X/40*(F(M+1)/(M-F(1,2)))**5/(M-1)**2
tail_upper = sum(pos(k) for k in range(7,M))+sc*far
tail_lower = s*F(5,9)*(sum(radial(k,F(k)-F(1,2)) for k in range(7,M))+far)
assert tail_upper > F(".000297027") and tail_lower > F(".000963622")
hi = F(".009101") - (1-rho)*sum([floor1,floor2,*floors,F(".000297027")])
lo = F("-.123224") + (1-rho)*F(".000963622")
assert F("-.123211") < lo < 0 < hi < F(".008961")
print("E[C^(3/4)] upper, final pre-rounding endpoints:", float(B), float(lo), float(hi))
