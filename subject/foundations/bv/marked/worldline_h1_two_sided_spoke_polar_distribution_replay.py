import sympy as S
t=S.symbols('t')
def hpoly(r,p,j):
 d=r+p
 def M(u,v,n):
  if u<0 or v<0:return 0
  R=0
  for k in range(u+1):
   l=2*n-k
   if not 0<=l<=v:continue
   L=S.Rational(2*n-p+2*v-2*l,2)
   B=j+S.Rational(d,2)-L
   assert L+1>0 and B>0,(r,p,j,u,v,n,k,l,L,B)
   R+=S.binomial(u,k)*S.binomial(v,l)*(-1)**l*S.factorial2(2*n-1)/2**n*S.gamma(L+1)*S.gamma(B)/S.gamma(L+1+B)
  return S.simplify(R)
 P=0
 for n in range(d//2+1):
  c=0
  if j:c+=j*M(r,p,n)*t**(d+1-2*n)
  if d-1-2*n>=0:c-=S.Rational(1,2)*(r*M(r-1,p,n)-p*M(r,p-1,n))*(1-t**2)*t**(d-1-2*n)
  P+=S.gamma(S.Rational(d+1,2)-n)*c
 return S.factor(S.expand(P))

def D(r):return S.gamma(S.Rational(3,2))*S.gamma(S.Rational(1,2))**r/S.gamma(S.Rational(r+3,2))
for r in range(7):
 for p in range(7):
  norm=(r+1)*(p+1)*D(r)*D(p)*S.pi**(-S.Rational(r+p+1,2))
  for j in range(7):
   poly=S.simplify(norm*hpoly(r,p,j))
   if j:
    rhs=(1-p%2)*t**(r+1)+(p%2-r%2)*S.rf(S.Rational(p+1,2),j)/S.rf(S.Rational(r+p+2,2),j)
   else:
    rhs=(1-p%2)*(t**(r+1)-r%2)-(1-r%2)*(t**(p+1)-p%2)
   assert S.expand(poly-rhs)==0,(r,p,j,poly,rhs)
print('343 exact finite beta sums match two-sided polar-axis formulas')
