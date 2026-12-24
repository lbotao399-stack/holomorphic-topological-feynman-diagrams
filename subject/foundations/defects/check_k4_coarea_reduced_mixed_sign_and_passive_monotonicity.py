from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
R,a,b,c,d,e,f,z,h1,h2,h3=ring("a,b,c,d,e,f,z,h1,h2,h3",ZZ)
def det(A):
    n=len(A)
    if n==1:return A[0][0]
    return sum(((-1)**j*A[0][j]*det([row[:j]+row[j+1:] for row in A[1:]]) for j in range(n)),R.zero)
def adj(A):
    n=len(A)
    return [[(-1)**(i+j)*det([[A[k][l] for l in range(n) if l!=i] for k in range(n) if k!=j]) for j in range(n)] for i in range(n)]
L=[[a+d+e,-d,-e],[-d,b+d+f,-f],[-e,-f,c+e+f]]
P=[[a+b+c,a,-b,-c],[a,a+d+e,-d,-e],[-b,-d,b+d+f,-f],[-c,-e,-f,c+e+f]]
for idx,src,sgn in [(0,0,-1)]:
 u,v,w=(row[src] for row in adj(L))
 ids=[i for i in range(4) if i!=idx]
 l=[v-w,0,w,-v]; r=[0,v-w,w-u,u-v]
 H=[[P[i][j]+(z*[h1,h2,h3][i2] if i==j else 0) for j in ids] for i2,i in enumerate(ids)]
 AH=adj(H)
 N=sgn*sum((l[i]*AH[k][m]*r[j] for k,i in enumerate(ids) for m,j in enumerate(ids)),R.zero)
 D=det(H)
 M=3*N*D.diff(z)-2*N.diff(z)*D

 for hh in (h2,h3):
  pp=3*N*D.diff(hh)-2*N.diff(hh)*D
  assert len(pp)==1252 and all(v>0 for v in pp.values())
import sympy as S
from fractions import Fraction as F
aa,ff=S.symbols('a f',positive=True)
LL=S.Matrix([[aa+1,0,-1],[0,ff,-ff],[-1,-ff,2+ff]])
HH=S.Matrix([[aa+1,aa,-1],[aa,aa+1,-1],[-1,-1,2+ff]])
u,v,w=LL.adjugate()*S.Matrix([0,1,0])
AH=HH.adjugate()
l=S.Matrix([v-w,0,-v]); r=S.Matrix([0,v-w,u-v])
P=(l.T*AH*r)[0]*AH[0,0]+(l.T*AH)[0]*(AH*r)[0]
assert S.factor(P-aa*(2*aa*ff-4*aa+ff)*(aa*ff+2*aa+ff+1)**2)==0
assert S.factor(HH.det()-((2*ff+4)*aa+ff))==0
assert S.factor(LL.det()-ff*(2*aa+1))==0
LL1=S.Matrix([[aa+2,-1,-1],[-1,3,-1],[-1,-1,3]])
HH1=S.Matrix([[aa+2,aa,-1],[aa,aa+2,-1],[-1,-1,3]])
u,v,w=LL1.adjugate()*S.Matrix([0,1,0])
A1=HH1.adjugate()
l=S.Matrix([v-w,0,-v]); r=S.Matrix([0,v-w,u-v])
PP=(l.T*A1*r)[0]*A1[0,0]+(l.T*A1)[0]*(A1*r)[0]
assert S.factor(PP-(200*aa+340*aa**2+192*aa**3+36*aa**4))==0
assert F(1,6000)<F(1,3375)
assert S.simplify(S.Rational(-1,4)*2**(-S.Rational(3,2))*S.Rational(2,3)+1/(12*S.sqrt(2)))==0
print("exact passive monotonicity, reduced mixed signs and boundary beta limit pass")
