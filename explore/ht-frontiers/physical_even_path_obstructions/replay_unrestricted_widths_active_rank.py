from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8

Act=[E.index(x) for x in [(0,8),(1,2),(2,3),(5,6),(0,4)]]
print("active-return rank",C[:,Act].rank(),"base", C[:,[j for j in range(17) if j not in Act]].rank())
assert C[:,Act].rank()==5 and C[:,[j for j in range(17) if j not in Act]].rank()==8
