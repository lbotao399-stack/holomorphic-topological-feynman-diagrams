import sys
from pathlib import Path
for parent in Path(__file__).resolve().parents:
    solver_directory = parent / "explore/circuit-general/cores"
    if (solver_directory / "odd_three_point.py").is_file():
        sys.path.insert(0, str(solver_directory))
        break
else:
    raise RuntimeError("Run from a checkout of holomorphic-topological-feynman-diagrams")
from fractions import Fraction as R
from itertools import combinations
import odd_three_point as solve,halfq,gutil
E=((0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(1,4))
stars=(1,3);T=(0,2,4)
def pos(a,q):
 B=dict(zip(E,a));eds=lambda i,j:B.get(tuple(sorted((i,j))),0)
 return solve._position_integral(tuple(tuple(eds(u,v) for v in T) for u in stars),tuple(eds(u,v) for u,v in combinations(T,2)),q)
for q,n,d in [(R(9,2),2,2),(R(11,2),2,6)]:
 picks=[]
 for S in combinations(range(8),d):
    a=tuple(n+int(i in S) for i in range(8))
    if gutil.convergent(E,[q-v for v in a],q):picks.append(a)
 for a in picks[:4]:
    v=pos(a,q);w=halfq.wheel_value(a[4:],a[1:4]+a[:1],q)
    desired={(( 'sqrtpi',int(k)),):c for k,c in zip((4,8),v) if c}
    print('W4_TREE_POSITION_VS_DUAL_MOMENTUM',q,a,v,w,flush=True)
    assert desired==w
