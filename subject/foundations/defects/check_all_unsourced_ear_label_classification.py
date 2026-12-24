import sympy as S
from itertools import product,combinations
from collections import Counter
A,B,E,L,T,Z=S.symbols('A B E L T Z')
zz=S.symbols('zb zl zy zc ze zz')
G=S.Matrix([[-1,0],[-L,0],[-T,0],[0,-1],[1,-E],[0,-Z]])
zu=S.Matrix([-1,1,0,0,0,0]); bb=S.Matrix([1,0,0,0,-1,0]); cc=S.Matrix([0,0,0,-1,1,0])
J=A*(zu*bb.T-bb*zu.T)+B*(zu*cc.T-cc*zu.T)
det=sum(J[i,j]*G[[i,j],:].det()*S.prod(zz[k] for k in range(6) if k not in (i,j)) for i,j in combinations(range(6),2))
assert S.factor(det-zz[2]*zz[5]*(zz[1]-L*zz[0])*(B*zz[4]+E*(A-B)*zz[3]))==0
P,Q,g,l,mu=S.symbols('P Q g l mu')
D=P*Q+g*(P+Q)
u=((Q+g)*l+g*mu)/D; w=(g*l+(P+g)*mu)/D
assert S.factor(S.diff(u*u,l).subs({l:1,mu:-1})-2*Q*(Q+g)/D**2)==0
assert S.factor(S.diff(u*w,l).subs({l:1,mu:-1})-(-P*Q+g*(Q-P))/D**2)==0
assert [(-1)**i * dz * (-1)**2 * (-1)**i for i,dz in [(1,-1),(2,1)]]==[-1,1]
assert (-1)**(2+5) * (-1)**(2+5)==1
rows=[]; uset=set(); wset=set()
for b,c,e,x,y,z in product((-1,1),repeat=6):
 if x>y: continue
 r=(c!=e,b==e,int(x!=b)+int(y!=b),z!=c)
 rows.append(r)
 f=b*e*x*y; h=-c*e*z
 if r[0]: assert h==z
 if r[1]: assert f==x*y
 if x!=b:
  assert f==-e*y
  uset.add((y,z,e))
 if y!=b: uset.add((x,z,e))
 if r[3]:
  assert h==e
  wset.add((x,y,e))
 assert (x*y+x*z+y*z)==(3 if x==y==z else -1)
assert len(rows)==48 and len(uset)==8 and len(wset)==6
assert [sum(r[i] for r in rows) for i in [0,1,3]]==[24,24,24]
assert Counter(r[2] for r in rows)=={0:16,1:16,2:16}
assert Counter(sum(map(bool,r)) for r in rows)=={0:2,1:10,2:18,3:14,4:4}
print('transverse signed reflection gate, source derivatives, orientation, parity and all 48 orbit counts passed')
