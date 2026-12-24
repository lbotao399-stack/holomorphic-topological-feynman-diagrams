import sympy as S
from itertools import combinations
E=[(0,1),(0,1),(1,2),(2,3),(2,3),(2,3)]
for sign in [(1,1,1,1,1,1),(1,-1,1,1,-1,1)]:
 rows=S.Matrix([[int(h==j)-sg*int(t==j) for j in range(4)] for (t,h),sg in zip(E,sign)])
 circ=[]
 for size in range(1,7):
  for I in combinations(range(6),size):
   if rows[list(I),:].rank()<size and all(rows[[k for k in I if k!=j],:].rank()==size-1 for j in I):circ.append(sum(2**i for i in I))
 print('exact circuit masks',sorted(circ))
 assert sorted(circ)==([3,24,40,48] if sign[1]==1 else [31,40,55])

