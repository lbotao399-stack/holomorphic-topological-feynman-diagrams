"""Standalone Fraction replay, no imports of full cubature sources."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from sys import argv

root = Path(argv[1])
deps = {
    "retained_jacobian_angular_finite_prefix.md": "4a2e80cf01349a3f40854c1ec5ba732759c72f492993579e7ccac219afcd0508",
    "retained_jacobian_angular_finite_prefix.py": "e380b897667b3bb692d885c72cff6d6c8c17c063e4451319049d2a33f40fe304",
    "Haar_holder_whole_prefix_tail.py": "81882fdee6238a831d8cead105882d709fa1a3d2b91fe3603b8e505ac3beff27",
    "whole_k1_refined_Haar_sides.py": "31a67092c990b6fd231a2e5a50e7d3c16802f95be9705e2a76b3920d1d14d886",
}
for name, h in deps.items():
    p = root / ("ht_mixed_K5_EA_" + name)
    assert sha256(p.read_bytes()).hexdigest() == h, p
assert sha256(Path(__file__).with_name("SIGNED_TAIL_LEDGER.md").read_bytes()).hexdigest() == (
    "13ec5107d789e2eafecec62e24b84f9d447a49b49e756858a150f9cbab695ff0"
)

pol = {0:1, 2:5, 4:-5, 6:-1}
def moment(j): return sum(F(v,i+j+1) for i,v in pol.items())
angle = (moment(0)+2*moment(2)+moment(4))/(4*moment(0))
assert angle == F(76,165)
X = F(1773,1000)*F(45,112)*F(22,7)
assert F(1773,1000)**2 > F(22,7)
haar = F(817,1000)
assert haar**2 > F(2,3)

def per(k, jacobian):
    b = F(k)-F(1,2)
    J6, J7 = ((2*b+1)/(2*b+7), (2*b+1)/(2*b+8)) if jacobian else (1,1)
    return F(9,32)*F(8,15)*X/120*(k+1)**5*(
        F(40,(2*k+1)*(2*k+3))/b**6*J6 + F(60,2*k+1)/b**7*J7
    )

M = 256
far = X/40 * (F(M+1)/(M-F(1,2)))**5/(M-1)**2
C = sum(per(k,False) for k in range(7,M)) + far
D = sum(per(k,True) for k in range(7,M)) + far
assert 0 < far < D < C < F(".002899")
mag_lower, upper = haar*F(5,9)*D, haar*F(4,9)*angle*D
lo = F("-.125159")+C-mag_lower
hi = F(".013833")-C+upper
assert F("-.123224") < lo < 0 < hi < F(".011290")
print("old cap, new tail magnitude lower and upper:", *(float(v) for v in (C,mag_lower,upper)))
print("directed inputs to final outward rounding:", float(lo), float(hi))
