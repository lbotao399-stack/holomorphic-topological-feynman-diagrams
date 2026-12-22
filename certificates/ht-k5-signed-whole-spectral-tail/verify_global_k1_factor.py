"""Exact all-shape angular factor and one-time global k1 recomposition."""
from fractions import Fraction as F
from math import comb
from hashlib import sha256
from pathlib import Path

assert sha256(Path(__file__).with_name("RETAINED_ANGULAR_LEDGER.md").read_bytes()).hexdigest()==(
    "c215646de3776e1be21098b5583f4c8c30810cfabeb841e9a0d6a31b0a946b11")
c,B=F(3,4),F(1)
for n in range(1,129):
    B-=c*F(comb(2*n,n),4**n)
    c*= (n-F(3,4))/(n+1)
g=F(".82261")
assert 0<B<g**3
S=F(97675686161359,10**15*20*18**2)*6*F("1.773")*F(32,120)*F(".8053")
whole_floor=F(".0049006")*F(".8053")/F(".817")
total_save=(1-g)*whole_floor+(g-F(".738"))*S
previous=F(6543653527597551886373,140625000000000000000000000)
assert total_save>previous>0
direct=F(".007997")-total_save
from_rounded_local=F(".007951")-(total_save-previous)
assert 0<direct<=from_rounded_local<F(".007138")
print("moment cap, whole debit floor, two latest outward diagnostics:",
      *(float(x) for x in (B,total_save,direct,from_rounded_local)))
