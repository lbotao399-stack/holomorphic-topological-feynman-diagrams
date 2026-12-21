import sympy as s
from sympy.polys.matrices import DomainMatrix
z=s.symbols('Z1:6');u=s.symbols('U1:6')
edges=[tuple(map(int,e)) for e in '03 02 34 01 12 14 35 25 45'.split()]
B=s.zeros(9,5)
for k,(i,j) in enumerate(edges):
 if i:B[k,i-1]=-1
 if j:B[k,j-1]=1
M=(-s.diag(*(B*s.Matrix(u)))*B).row_join(s.diag(*(B*s.Matrix(z)))*B[:,:4])
m=DomainMatrix.from_Matrix(M)
D=m.det().as_expr()
F=s.factor(D/u[-1])

import numpy as np
from itertools import permutations
F=s.Poly(s.expand(F),*u,*z)
rows=[]; src1=(2,2,1,3); src2=(2,2,1,2)
for mon,c in F.terms():
 us=[i for i,e in enumerate(mon[:5]) for _ in range(e)]
 zs=[i for i,e in enumerate(mon[5:]) for _ in range(e)]
 rows.append((c,us,zs))
from itertools import combinations_with_replacement
Z=(0,*z)
PG=[]
for p in permutations(range(6)):
 es=[tuple(sorted((p[i],p[j]))) for i,j in edges]
 if set(es)!=set(edges):continue
 idx=[edges.index(k) for k in es]; sig=(-1)**sum(x>y for j,x in enumerate(idx) for y in idx[j+1:])
 PG.append((p,sig))
assert len(PG)==12

test0=(5*z[0]**3*z[2]+z[0]**3*z[4]-8*z[0]**2*z[2]**2+4*z[0]*z[2]**3)
f=s.expand(sum(sg*test0.xreplace(dict(zip(z,[Z[qq[i]]-Z[qq[0]] for i in range(1,6)]))) for qq,sg in PG))

a,x,y,w,b=z
def P(h):return s.expand(sum(sg*h.xreplace(dict(zip(z,[Z[qq[i]]-Z[qq[0]] for i in range(1,6)]))) for qq,sg in PG))
h0=y*y*x*(w-y); g20=y*x*x*(w-y); g30=x**3*(w-y); g40=x*x*(w-y)**2; f50=a*y*(a-y)**2
f,h,g2,g3,g4,f5=map(P,[test0,h0,g20,g30,g40,f50])
fs=[s.Poly(z0,*z) for z0 in [f,h,g2,g3,f5]]
supp=sorted(set().union(*(p.monoms() for p in fs)))
M=s.Matrix([[r.coeff_monomial(a) for a in supp] for r in fs]).T
assert M.rank()==5
assert s.expand(g4-h+f/4+3*g2-11*g3/12)==0
assert all(x.subs({a:0,z[1]:0})==0 and x.subs({w:y,b:y})==0 for x in [f,h,g2,g3])
assert s.expand(f5.subs({a:0,z[1]:0})+(y-w)*(y-b)*(w-b)*(y+w+b))==0
print('5 signed prism directions independent; exact g4 relation and collapse scope checked')

mons=[s.prod(a) for a in combinations_with_replacement(z,4)]
assert len(mons)==70
orbit=[s.Poly(P(a),*z) for a in mons]
exponents=sorted(set().union(*(o.monoms() for o in orbit)))
M=s.Matrix([[o.coeff_monomial(e) for e in exponents] for o in orbit])
assert M.rank()==5
print('Full degree-four signed projection image has rank 5 across all 70 inputs')
