import sympy as S
from math import factorial
from fractions import Fraction as F
P,Q=S.symbols('P Q');r=S.Rational
def Wick(a,b):
 return sum(S.Integer(factorial(a)*factorial(b))/(factorial(k)*factorial((a-k)//2)*factorial((b-k)//2)*2**((a+b-2*k)//2))*(Q+1)**((a-k)//2)*(P+1)**((b-k)//2) for k in range(min(a,b)+1) if (a-k)%2==(b-k)%2==0)
B=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
for p,q,target in [(2,3,r(1,35)),(1,2,r(1,45))]:
 m=(p+q-1)//2
 N=S.expand((Q+2)*Wick(p,q+1)-(P+2)*Wick(p+1,q))
 T=0
 for (i,j),v in S.Poly(N,P,Q).terms():
  assert i+j>0 and r(p,2)+r(3,2)-j>0 and r(q,2)+r(3,2)-i>0
  T+=v*B(r(q,2)+r(3,2)+j,r(p,2)+r(3,2)-j)*B(i+j,r(q,2)+r(3,2)-i)
 pref=(-1)**m*r(1,2**(m+1))*S.gamma(r(3,2))**2*S.pi**r(p+q,2)/(S.gamma(r(p,2)+r(3,2))*S.gamma(r(q,2)+r(3,2)))
 assert S.simplify(T*pref/S.pi**(m+1))==target
 # direct hol complementary orientation
 e=[(0,1)]
 for x in range(3,3+p):e.extend([(0,x),(x,1)])
 c=len(e); e.extend([(0,2),(1,2)])
 for z in range(3+p,3+p+q):e.extend([(0,z),(z,2)])
 E=len(e)
 G=S.Matrix([[int(a==v)-int(b==v) for v in range(1,p+q+3)] for a,b in e])
 co=[]
 for i in range(p):
  rr=[0]*E;rr[0]=-1;rr[1+2*i]=rr[2+2*i]=1;co.append(rr)
 for i in range(q):
  rr=[0]*E;rr[c]=-1;rr[c+2+2*i]=rr[c+3+2*i]=1;co.append(rr)
 rr=[0]*E;rr[0]=1;rr[c]=-1;rr[c+1]=1;co.append(rr)
 C=S.Matrix(co)
 I=[2+2*i for i in range(p)]+[c+1]+[c+3+2*i for i in range(q)]
 assert G.row_join(S.eye(E)[:,I]).det()/C[:,I].det()==(-1)**(m+1)
 assert (-1)**(m+1+p+q)==(-1)**m
 print('p,q',p,q,'direct coefficient / pi^(m+1)',target)
assert F(5,4)<F(9,7)<F(49,36)
assert F(9,1260)>F(4,10**5)
assert F(1,3)*(F(49,1620)-F(1,35))>F(4,10**5)
print('exact Wick/Beta amplitudes, direct determinant orientations and finite broad-width margins passed')
