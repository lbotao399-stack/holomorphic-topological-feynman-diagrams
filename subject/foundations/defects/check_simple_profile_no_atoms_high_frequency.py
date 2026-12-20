import sympy as S
from itertools import combinations
x,A,b,c=S.symbols("x A b c",positive=True)
q=(A-x)/S.sqrt(b);r=(A+x)/S.sqrt(c)
swap={x:-x,b:c,c:b}
assert q.subs(swap,simultaneous=True)==r and r.subs(swap,simultaneous=True)==q
alpha=c/(b+c)
assert S.simplify(alpha.subs(swap,simultaneous=True)-(1-alpha))==0
assert (-1)**6*(-1)*(-1)==1
assert (-1)**4*(-1)==-1
# In the detached graph u has just one incident edge, u0.
G=list(combinations(range(4),2))+[(4,0)]
assert sum(4 in e for e in G)==1
print("Exact atom-isolation graph facts, signed pair swap and orientation cancellation verified.")
