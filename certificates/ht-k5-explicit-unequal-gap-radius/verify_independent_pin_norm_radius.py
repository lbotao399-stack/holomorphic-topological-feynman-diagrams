"""Exact arithmetic replay for the supplementary L1 pin-norm estimate."""
import hashlib
import sys
from fractions import Fraction as F
from pathlib import Path

parent = Path(sys.argv[1])
assert hashlib.sha256(parent.read_bytes()).hexdigest() == (
    "f43132618789122d8c3ff33cd29fab5dee5224a8e4826a7db40cd95e5468225a"
)
norm, kernel, kernel_slope = 2, 453600, 99678600
outer, center = 406, 8
bound = norm**3 * kernel_slope + kernel * norm**2 * (2 * outer + center)
margin = F(2, 5) * F(".192") * F(3, 4) * F(4, 5) * F(".0002")
assert bound == 2285236800 and margin == F(".000009216")
assert bound * 120000 < 2**48
assert F(4, 10**15) < margin / bound < F(41, 10**16) < F(1, 100)
print("Exact 2^-48 and 4e-15 conditional radius bounds passed.")
