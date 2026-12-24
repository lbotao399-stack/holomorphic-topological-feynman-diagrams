import sympy as S
B=lambda a,b:S.gamma(a)*S.gamma(b)/S.gamma(a+b)
# Independent direct Gaussian Wick audit before using any factored conditional expectation.
z1,z2,b1,b2,u=S.symbols('z1 z2 b1 b2 u')
Y1,Y2,B1,B2,U=S.symbols('Y1 Y2 B1 B2 U')
g1,g2,h1,h2,e=S.symbols('g1 g2 h1 h2 e')
t,C=S.symbols('t C',positive=True)
qz=[Y1-z1,Y2-z2];qb=[B1-b1,B2-b2];qu=U-u
Delta=(U*b2-u*B2)/2
def wick(P):
 f=P.subs({z1:t*Y1+g1,z2:t*Y2+g2,b1:t*B1+h1,b2:t*B2+h2,u:t*U+e},simultaneous=True)
 ans={}
 for (i,j,k,l,m),v in S.Poly(S.expand(f),g1,g2,h1,h2,e).terms():
  if i!=k or j!=l or m%2:continue
  n=i+j+m//2
  ans[n]=ans.get(n,0)+v*S.factorial(i)*S.factorial(j)*S.factorial2(m-1)/2**(m//2)
 return {n:S.factor(v) for n,v in ans.items() if v!=0}
from itertools import product
tab={}; ims=list(product(range(2),repeat=4))
for m,e0,a,b0 in ims:
 Delta0=(U*[b1,b2][m]-u*[B1,B2][m])/2
 P=(U-u)*Delta0*[z1,z2][e0]*((u**2 if a==b0 else 0)+2*[b1,b2][a]*[z1,z2][b0])
 out=0
 for ell,F in wick(P).items():
  for (i,),c in S.Poly(F,t).terms():
   out+=c*B(i+ell,S.Rational(2*ell-1,2))*S.gamma(3-ell)*(B1*Y1+B2*Y2+U**2)**(ell-1)
 tab[(m,e0,a,b0)]=S.Poly(S.expand(out),Y1,Y2,B1,B2,U)
features=sorted(set().union(*(p.monoms() for p in tab.values())))
T=S.Matrix([[tab[c].coeff_monomial(t0) for c in ims] for t0 in features])
assert len(features)==14 and T.rank()==12
print('features',len(features),'rank',T.rank())
assert len(T.nullspace())==4
# Colour order commutator at each fixed endpoint.
X=S.factor((tab[(1,0,0,1)]-tab[(0,1,1,0)]).as_expr())
assert S.expand(X-S.Rational(8,105)*(Y1*B1-Y2*B2)*(2*U**2-(Y1*B1+Y2*B2+U**2)))==0

s0=S.Matrix([d if (d:=int(m==e0)*int(a==b0)) else 0 for m,e0,a,b0 in ims])
s1=S.Matrix([int(m==b0)*int(e0==a)-S.Rational(1,2)*int(m==e0)*int(a==b0) for m,e0,a,b0 in ims])
Y=S.Matrix.hstack(T*s0,T*s1)
assert Y*(S.Matrix([-S.Rational(3,7),1]))==S.zeros(len(features),1) and Y.rank()==1
for H in [S.Matrix([[0,1],[0,0]]),S.Matrix([[0,0],[1,0]]),S.diag(1,-1)]:
 V=S.Matrix([3*int(m==e0)*H[a,b0]-2*H[m,e0]*int(a==b0) for m,e0,a,b0 in ims])
 assert T*V==S.zeros(len(features),1)
print("exact rank 12, 3 traceless + 1 singlet kernel directions, and nonzero color-order numerator checked")
