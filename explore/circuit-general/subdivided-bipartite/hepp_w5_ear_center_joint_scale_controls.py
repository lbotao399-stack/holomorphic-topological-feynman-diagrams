"""Exact small algebra controls for the expanded source-plane symmetry."""
from fractions import Fraction as F
from itertools import permutations
from math import factorial, comb
import sympy as S

E_edges={(0,1),(0,2),(0,3),(0,4),(0,5),(1,2),(2,3),(3,4),(4,5),(5,6),(1,6),(0,7),(3,7)}
I=tuple(range(8));R=(0,5,4,3,2,1,6,7)
d=[sum(i in e for e in E_edges) for i in I]
autos=[]
for z in permutations(I):
    if any(d[i]!=d[z[i]] for i in I):continue
    if {tuple(sorted((z[i],z[j]))) for i,j in E_edges}==E_edges:autos.append(z)
assert set(autos)=={I,R}
p,c,s=S.symbols("p c s")
l=S.symbols("l0:7")
a=S.symbols("a");b=S.symbols("b")
star=[-S.Rational(1,2),0,0,-S.Rational(1,2),0,0,0,1]
M=[-3,1,-1,1,-1,1,1,1]
E=[u-v for u,v in zip(M,star)]
A=[0,a,b,0,-b,-a,0,0]
H=[-1,0,0,1,0,0,0]
assert sum(E)==sum(A)==sum(H)==0
assert [E[k] for k in R]==E and [A[k] for k in R]==[-u for u in A]
def reduce7(v,p):
    q=list(v[:7]);q[0]+=(1-p)*v[7];q[3]+=p*v[7]
    return q
def J(v):
    w=[-v[i] for i in range(7)]+[1];w[0]-=1;w[3]-=1
    return w
raw=[*l,1]
assert [S.expand(u+v) for u,v in zip(reduce7(J(raw),p),reduce7(raw,1-p))]==[0]*7
lam=[v+c*u+s*w for v,u,w in zip(star,E,A)]
assert all(S.expand(u-v)==0 for u,v in zip(reduce7(lam,p),
              [c*u+s*w+(p-S.Rational(1,2))*h for u,w,h in zip(E,A,H)]))
assert J(M)==[2,-1,1,-2,1,-1,-1,1]
# Unfolded homogeneous form constraints: J odd total retained degree 5,
# R odd in s, ear integral kills odd u, global q6=c requires c degree >=1.
allowed=[(i,j,k) for i in range(1,6) for j in range(1,6,2) for k in range(0,6,2) if i+j+k==5]
assert allowed==[(2,1,2),(2,3,0),(4,1,0)]
assert [F(factorial(5),factorial(i)*factorial(j)*factorial(k))*F(1,(k+1)*2**k) for i,j,k in allowed]==[F(5,2),F(10),F(5)]
# An allowed structural ambiguity is invisible on the measured c=1 plane.
u=p-S.Rational(1,2)
F0=c**4*s;F1=12*c*c*s*u*u
ambiguity=S.integrate(F0-F1,(p,0,1))
assert S.expand(ambiguity)==c**4*s-c*c*s
assert ambiguity.subs(c,1)==0 and ambiguity.subs(c,2)!=0
print("graph automorphisms:",autos,"; exact joint monomials and ambiguity:",allowed,ambiguity)
