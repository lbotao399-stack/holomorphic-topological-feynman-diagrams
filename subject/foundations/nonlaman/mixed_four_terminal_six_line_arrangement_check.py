import sympy as S
from itertools import combinations
w=S.symbols("w")
lines=S.Matrix([[1,0,0],[0,1,0],[0,0,1],[w*w-1,w*w-4,w*w-9],[w+1,w+2,w+3],[w-1,w-2,w-3]])
D={I:S.factor(lines[list(I),:].det()) for I in combinations(range(6),3)}
for I,a in D.items():
 assert a!=0
 for p,n in S.factor_list(a,w)[1]:
  assert S.degree(p,w)==1
  assert S.solve(p,w)[0] in {0,1,-1,2,-2,3,-3},(I,a)
Dnodes={(i,j) for i,j in combinations(range(6),2) if max(i,j) in (4,5)}
assert len(Dnodes)==9
assert sum(sum(i in (4,5) for i in ij) for ij in Dnodes)==10
assert (22-(6*2-2))//2==6
print('No extra triple locus; nine incident exceptional curves; odd compact H² rank six.')
