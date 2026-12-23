"""New fibre checks and marked-source profiles at length five."""
from contextlib import redirect_stdout
from io import StringIO
from collections import Counter
from pathlib import Path
from runpy import run_path
from itertools import combinations, combinations_with_replacement

with redirect_stdout(StringIO()):
    src=run_path(str(Path(__file__).with_name("one-fourth.py")))
profiles, fields, fits = [src[k] for k in ('profiles','fields','fits')]
smooth = set()
transverse = set()
nodal = set()
counts = Counter()


def options(kind,cs,q):
    return (a for a in combinations([t for t in fields(kind) if t[0] in cs],q) if fits(cs,a))


def rest(cs,ts):
    ls=list(cs)
    for t in ts: ls.remove(t[0])
    return tuple(ls)


for k,cs,f,b,sigma in profiles():
    if k<3 or sigma!=5: continue
    counts[k]+=1
    for (v,) in options("smooth",cs,1):
        rem=rest(cs,[v])
        cap=sum(t+2 for t in rem)
        if cap>=11:
            assert v[0]==2 and not f and 1 in rem
            assert 2 not in rem or cap==11
            smooth.add((rem,b,cap))
    for ts in options("smooth",cs,2):
        rem=rest(cs,ts)
        nodal.add((cs,rem))
        assert sum(t+2 for t in rem)+6<12
    for kind in ("cusp","transverse"):
        assert not any(options(kind,cs,4))
        for ts in options(kind,cs,3):
            rem=rest(cs,ts)
            if kind=="cusp":
                if not any(not t[1] and t[2]<=5 and t[0] not in rem for t in ts):
                    assert cs==(1,1,2,3) and rem==(1,)
                    assert [(v[1],v[2]) for v in ts]==[(0,2),(1,0),(1,1)]
            else:
                assert any(not t[1] and t[3]=='Y' for t in ts)
                if all(t[3]=='Y' for t in ts):
                    p=sum(t[1] for t in ts)
                    if not rem: assert 2*sum(cs)-14-2*p>-5
                    else:
                        transverse.add((cs,rem,p))
                        assert cs==(1,1,2,3) and rem==(1,) and p in (0,1)
                else:
                    assert sum(t[0] for t in ts)-3+sum(j+2 for j in rem)+2<10
    for ts in options("tangent",cs,4):
        assert not rest(cs,ts)
        assert any((c,0,c+1,"Z") in ts for c in (1,2))
    assert not any(options("tangent",cs,5))
print("profiles", sorted(counts.items()))
print("smooth", sorted(smooth))
print("node", sorted(nodal))
print("transverse", sorted(transverse))


# Low quadratic duals by (extra charge after compensating t, maximum rotation).
# Coordinates w², vw, uw, zw, zv, zu in the tangent frame.
lows=[(4,2),(3,2),(2,0),(2,1),(1,1),(0,0)]
allowed=[]
for p in (0,1):
    for j in range(1,5):
        for a in range(j+1):
            for b in range(j-a+1):
                # u^a v^b w^(j-a-b) z^(4-j)
                if j==3 and (a,b)==(1,0): continue # paired off after inverting c
                spill=2 if j<=2 and (a,b)==(1,0) else 0
                for extra in combinations_with_replacement(lows,3):
                    cap=sum(m for _,m in extra)
                    weight=-2*p+2-2*j+2*a+b+sum(t for t,_ in extra)-spill
                    if weight > -5: continue
                    assert j in (3,4) and cap<j and a<2
                    if j==4 and (a,b)==(1,0) and (weight+5)%2==0:
                        assert p==1 and extra==((1,1),(0,0),(0,0))
                    allowed.append((p,j,cap))
print("low cases by (p,j,max rotation)", sorted(Counter(allowed).items()))
from fractions import Fraction
print("marked replacement coefficient", 3 * (1 - Fraction(6,11)))
