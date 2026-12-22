"""Exact rational signed-tail replacement; no source script imports."""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from sys import argv

root = Path(argv[1]) if len(argv) > 1 else None
deps = {
    "Haar_holder_whole_prefix_tail.md": "4117a10a6bd055dae18de034ff47a646daa10d50a351875cb81f901299c8c7d6",
    "Haar_holder_whole_prefix_tail.py": "81882fdee6238a831d8cead105882d709fa1a3d2b91fe3603b8e505ac3beff27",
    "one_sided_Haar_finite_prefix.md": "7e57f78ce8805d68d34373674d47097c201e96d7ee9a96a74165729a6c33fae7",
    "whole_k1_refined_Haar_sides.md": "13c7a681c45e2d44f745908dedbc81f1135716a81097271c5c4283f07778429e",
    "whole_k1_refined_Haar_sides.py": "31a67092c990b6fd231a2e5a50e7d3c16802f95be9705e2a76b3920d1d14d886",
    "shape_only_k1_archive_deletion.md": "89617cf676abab05a3122a00fcd6cf1d67e4dc85bac0c063113df28354f7718e",
    "k0_native_deficit_bound.md": "155eee407cff3af458fc7335d1b46d9337818cdc652ed2eb26f7c4635d7f7053",
}
if root is not None:
    for name, expected in deps.items():
        p = root / ("ht_mixed_K5_EA_" + name)
        assert sha256(p.read_bytes()).hexdigest() == expected, p

X = F(1773, 1000) * F(45, 112) * F(22, 7)
assert F(1773, 1000)**2 > F(22, 7)
def old_mode(k):
    b = k-F(1,2)
    return F(9,32)*F(8,15)*X/120*(k+1)**5*(
        F(40,(2*k+1)*(2*k+3))/b**6 + F(60,2*k+1)/b**7
    )

M = 256
C = sum(old_mode(k) for k in range(7,M))
C += X/40*(F(M+1)/(M-F(1,2)))**5/(M-1)**2
assert F(".00289870") < C < F(".002899")
haar = F(817,1000)
assert haar**2 > F(2,3)
tail_lower_mag = F(5,9)*haar*C
tail_upper = F(4,9)*haar*C
lo = F("-.125159") + C - tail_lower_mag
hi = F(".013833") - C + tail_upper
assert F("-.123576") < lo < 0 < hi < F(".011987")
print("old cap, new tail magnitude lower and upper:", *(float(z) for z in (C,tail_lower_mag,tail_upper)))
print("directed inputs to final outward rounding:", float(lo), float(hi))
