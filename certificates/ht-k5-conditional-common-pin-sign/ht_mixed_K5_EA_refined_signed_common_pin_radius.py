"""Exact scalar audit; no shape integrals computed.
Inputs are the analytical bounds staged in the two pinned Markdown notes.
"""
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path
from math import factorial
root=Path(__file__).resolve().parent
provenance={
'ht_mixed_K5_EA_exact_common_pin_cusp_limit.md':'04ce6ee37cc57d0b3d797539fd86368dfe1b5806db1a92eb36dd2f6af9af83b5',
'ht_mixed_K5_EA_explicit_signed_common_pin_radius.md':'5702ea65f9e440caa3cd14a87ca4fb1ba7b94eee6dd9c4e11616a4b4154f0c91',
}
for name,h in provenance.items():
    assert sha256((root/name).read_bytes()).hexdigest()==h
assert F(1536*369,2**180)+F(26640,2**40)<F(2,3645*64)
assert F(360,2**100)<F(1,64)
# cosh1 upper by positive even Taylor; next-term ratios <=1/132.
assert sum(F(1,factorial(2*n)) for n in range(5))+F(1,factorial(10))/(1-F(1,132)) < F(19,12)
assert F(19,12)**3<4
assert F(1,2)*F(2,15)*F(3,16)==F(1,80)
# Exact relative height area; scalar 3*(2^2)*6/(4-1)^2.
assert F(3*4*6,9)==8
H=F(1,2**11)
assert H<F(1,12) and F(27,4)*H+3*H**2<=7*H
r=42*H+F(126,2**62)+80*(F(112*71,2**31)+F(416,2**20))
assert r<F(7,128) and F(1,16)-F(7,128)==F(1,128)
assert F(1,80)*F(1,128)==F(1,10240)
print("pinned old/new scalar radius budgets passed; delta <= 2^-31")
