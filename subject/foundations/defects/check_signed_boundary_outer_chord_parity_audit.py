from fractions import Fraction as F
import sympy as S
from itertools import combinations
def parity_check(edges, labels, root):
 for v in (set(sum(([a,b] for a,b in edges),[]))-{root}):
  if S.prod(z for e,z in zip(edges,labels) if v in e)!=(-1)**(1+sum(v==e[0] for e in edges)):
   yield v
def articulated(k):
 es=[]
 for j in range(k): es+=list(combinations([0,3*j+1,3*j+2,3*j+3],2))
 return es,[-1,-1,1,-1,-1,1]*k
def sourced(k):
 es=list(combinations(range(4),2))
 for j in range(k): es += [(0,4+j),(4+j,1)]
 return es,[-1,-1,1,-1,-1,1]+[1]*(2*k)
for kind in (articulated,sourced):
 for k in range(1,9):
  es,ch=kind(k);u=max(sum(([a,b] for a,b in es),[]))+1;root=u+1
  es += [(root,u),(u,0),(root,0)]
  want=(-1)**(1+sum(a==0 for a,b in es))*S.prod(z for edge,z in zip(es,ch+[1,1]) if 0 in edge)
  assert want==((-1)**(1+k) if kind==articulated else (-1)**k)
  assert list(parity_check(es,ch+[1,1,want],root))==[]
  assert list(parity_check(es,ch+[1,1,-want],root))==[0]
A,x,t,s=S.symbols('A x t s',positive=True)
q=(A-x)/S.sqrt(t);w=(A+x)/S.sqrt(s);ang=t/(t+s)
for sign in (1,-1):
 W=(A-sign*x)/S.sqrt(s)
 jac=S.Matrix([q,W,ang]).jacobian([x,t,s])
 if sign==1:
  assert S.simplify(jac.det())==0
 else:
  assert S.simplify(jac.det()+A/(S.sqrt(t*s)*(s+t)**2))==0
  norm=S.Matrix([[1,0,0,0]])
  ext=S.zeros(3,1).row_join(jac)
  ma=(-norm).col_join(ext); mb=ext[:1,:].col_join(norm).col_join(ext[1:,:])
  assert S.simplify(ma.det()-mb.det())==0
  # Deleting ordered lower face ta versus tb changes orientation once.
  for chi in (1,-1):
   assert S.simplify(chi*ma.det()+chi*(-mb.det()))==0
print('16 parity audits and two exact singleton signs pass')
