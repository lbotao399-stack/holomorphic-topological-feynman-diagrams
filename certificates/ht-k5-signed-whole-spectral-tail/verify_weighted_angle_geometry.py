"""Exact coefficient inequalities and archive geometry only; no amplitude evaluation."""
from fractions import Fraction as F
from hashlib import sha256
from math import factorial
from pathlib import Path
from sys import argv

p=Path(argv[1])
for fn,h in (
    ("ht_mixed_K5_EA_whole_k1_refined_Haar_sides.py","31a67092c990b6fd231a2e5a50e7d3c16802f95be9705e2a76b3920d1d14d886"),
    ("ht_mixed_K5_EA_shape_only_k1_archive_deletion.py","52bda8448c6922cf3fc060fabe1bfc9a2e8669e5c9bff27ab10f23183c64528f"),
):
    assert sha256((p/fn).read_bytes()).hexdigest()==h
def sinh_hi(x):
    n=9
    s=sum(x**(2*k+1)/factorial(2*k+1) for k in range(n))
    z=x**(2*n+1)/factorial(2*n+1)
    return s+z/(1-x*x/((2*n+2)*(2*n+3)))
for R,C in [(F(4,5),F(".837")),(F(1,2),F(".738"))]:
    assert (sinh_hi(R)/R)**6*F(5,16) < C**3
assert (F(".752")**3)*F("3.14") > F(4,3)
lo=[F(i,18) for i in range(19)]
s2=[(2*x/(1+x*x))**2 for x in lo]
tot={F(1,2):0,F(4,5):0}
owned={R:[] for R in tot}
for j in range(32):
    rl,ru=F(j,20),F(j+1,20)
    row={R:0 for R in tot}
    for i in range(18):
        tl,tu=lo[i:i+2]
        for m in range(18):
            v0,v1=s2[m:m+2]
            pu=ru*(1-tl*tl)
            qu=ru*(1-(1-tu*tu)*v0)
            du=ru*(1-(1-tu*tu)*(1-v1))
            pl=rl*(1-tu*tu)
            ql=rl*(1-(1-tl*tl)*v1)
            dl=rl*(1-(1-tl*tl)*(1-v0))
            if F(5,2)*max(pu,qu,du)-2*min(pl,ql,dl)<=F(2,3):
                continue
            for R in tot:
                if max(pu,qu)<=R:
                    row[R]+=1
                    owned[R].append((j,i,m))
    for R in tot: tot[R]+=row[R]
    if any(row.values()): print(j,*(row[R] for R in tot))
for R,n in tot.items():
    print("side cap, retained full-cell count, rational coordinate volume",
          str(R),n,F(n,20*18**2))
