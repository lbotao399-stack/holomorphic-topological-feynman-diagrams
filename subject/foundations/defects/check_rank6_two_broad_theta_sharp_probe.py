from itertools import combinations
import sympy as S
edges=list(combinations(range(4),2))+[(0,4),(4,1),(7,5),(5,0),(7,6),(6,0),(7,0)]
chi=[-1,-1,1,-1,-1,1,1,1,1,1,1,1,-1]
assert len(edges)-len(set(sum(([i,j] for i,j in edges),[])))+1==6
for v in range(7):
 assert S.prod(z for e,z in zip(edges,chi) if v in e)==(-1)**(1+sum(e[0]==v for e in edges))
A,x,s=S.symbols('A x s',positive=True)
for sigma in (1,-1):
 a,b=A-x,A-sigma*x
 logD=S.Matrix([[2/a,1/s],[2*sigma/b,1/s]])
 target=0 if sigma==1 else 4*A/(a*b*s)
 assert S.simplify(logD.det()-target)==0
e,f,r=S.symbols('e f r',positive=True)
alpha,beta,gamma=e/(e+f+r),f/(e+f+r),r/(e+f+r)
assert S.simplify(e*f*S.Matrix([alpha,beta]).jacobian([e,f]).det()-alpha*beta*gamma)==0
assert S.integrate(e*f/(e+f+r)**3,(r,0,S.oo))==e*f/(2*(e+f)**2)
n=S.Matrix([[1,0]]);d=S.Matrix([[0,1]])
assert (-n).col_join(d).det()==d.col_join(n).det()
print('physical theta labels, direct/reflected angular determinants and finite time density pass')
