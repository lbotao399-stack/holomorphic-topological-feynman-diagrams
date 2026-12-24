from fractions import Fraction as Q
from pathlib import Path
import re
import sys

lines = Path(sys.argv[1]).read_text().splitlines()
assert lines.count("SOURCE_STAGE_OK") == 1
assert lines.count("DENSITY_STAGE_OK") == 1
assert lines.count("remaining scaled through b=26/25 and t=1/4 certified") == 1
i, j = lines.index("SOURCE_STAGE_OK"), lines.index("DENSITY_STAGE_OK")
assert i < j == len(lines)-2
assert lines[j-1] == "remaining scaled through b=26/25 and t=1/4 certified"
m = re.fullmatch(r"EXIT 0 TEE 0 WALL_S (\d+)", lines[-1])
assert m and int(m[1]) <= 150
s_edges = [Q(n,10) for n in range(5)]
scharts = []
for row in lines[:i]:
    if row.startswith("positive moving witness slab "):
        _,_,_,_,l,h,*_=row.split()
        scharts.append((Q(l),Q(h)))
assert scharts == list(zip(s_edges,s_edges[1:]))

d0,d2 = Q(1,40),Q(1,26)
d1 = (d0+d2)/2
dcharts = {(d0,d1):[],(d1,d2):[]}
for row in lines[i+1:j-1]:
    if row.startswith("certified scaled slab "):
        _,_,_,dl,dh,tl,th,*_=row.split()
        dcharts[(Q(dl),Q(dh))].append((Q(tl),Q(th)))
for (dl,dh), leaves in sorted(dcharts.items()):
    t0,t1 = Q(2,25),Q(1,4)
    pos=t0
    for l,h in leaves:
        assert pos == l < h
        width=h-l
        assert width in ((t1-t0), (t1-t0)/2, (t1-t0)/4)
        assert ((l-t0)/width).denominator==1
        pos=h
    assert pos == t1
    print(dl,dh,len(leaves),"exact dyadic t leaves")
print("Verified two disjoint delta interiors with complete closed seams:")
print("delta in [1/40,1/26], t in [2/25,1/4]; four q guards covering [0,2/5].")
