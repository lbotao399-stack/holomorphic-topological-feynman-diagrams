import sympy as S
a=S.symbols('a')
q=S.Rational
rf=S.rf
A=[S.Integer(1),S.Integer(0)]
M={(0,0):(S.Integer(1),S.Integer(0))}
# I( a+i, 1-a+j ) = C I0 + D B(a+1/2,3/2-a)
def B(i,j):return rf(a+q(1,2),i)*rf(q(3,2)-a,j)/S.factorial(i+j+1)
for n in range(1,6):
 for i in range(n+1):
  j=n-i
  if i:
   u,v=M[i-1,j];w=(a+i-1)/n
   M[i,j]=(S.factor(w*u),S.factor(w*v+B(i-1,j)/(2*n)))
  else:
   u,v=M[0,j-1];w=(j-a)/n
   M[0,j]=(S.factor(w*u),S.factor(w*v-B(0,j-1)/(2*n)))
# j=-1,...,4 shape weights in a powers
C=[120,120,315,2865,4905,2355]
U=S.factor(sum(c*M[k,5-k][0] for k,c in enumerate(C)))
V=S.factor(sum(c*M[k,5-k][1] for k,c in enumerate(C)))
# pure pi P: k=2,3,4,5
W=S.factor(sum(C[k]*rf(a,k)*rf(1-a,5-k)/120 for k in range(2,6)))
# R half powers rho=-.5,+.5,+1.5,+2.5,+3.5. beta x=a+1/2+j
R=[-120,-160,1701,4120,2355]
X=S.factor(sum(c*B(j,4-j) for j,c in enumerate(R)))
print(U,V,W,X)

# exact factor after leading cos and sin
J=S.factor((V+X)*(q(1,2)-a))
print('SIMPLE',S.factor(U/2),J,S.factor(-W/2))

e=S.symbols('e');z3,z5=S.symbols('zeta3 zeta5')
Di=-(3*S.pi**2/6*e+7*z3*e**2+15*S.pi**4/90*e**3+31*z5*e**4)
C= S.series(-1/S.sin(S.pi*e),e,0,5).removeO()
Cs=S.series(1/S.cos(S.pi*e),e,0,5).removeO()
Out=S.series(32*S.pi**2/S.Integer(1819125)*(C*((U/2).subs(a,a/2+a/2).subs(a,S.Rational(1,2)+e)*Di+J.subs(a,S.Rational(1,2)+e))-S.pi*(W/2).subs(a,S.Rational(1,2)+e)*Cs),e,0,4).removeO().expand()
for i in range(4): print('Derivative',i,S.factor(Out.coeff(e,i)*S.factorial(i)))

assert S.cancel(U/2-5*(4*a**4+120*a**3+539*a*a+231*a+48)/4)==0
assert S.cancel(J-(2*a-1)*(48*a**4-9296*a**3-156368*a*a-452984*a-157065)/480)==0
assert S.cancel(-W/2+5*a*(a+1)*(2*a*a+138*a+331)/4)==0
table=[(q(12379,1819125),-q(256,24255)),(-q(923,606375),q(256,121275)),(q(1933,67375),-q(5024,121275)),(-q(204661,1819125),q(1312,8085)),(q(507611,1819125),-q(6976,17325)),(-q(1015841,1819125),q(3904,4851))]
for n,(x,y) in zip(range(-1,5),table):
 u=U.subs(a,n)/2;v=J.subs(a,n)
 if n>=1:
  assert U.subs(a,n)==W.subs(a,n)
  d=(S.diff(U-W,a)/2).subs(a,n)+u*S.harmonic(n-1)+v
 else:
  assert W.subs(a,n)==0
  d=-S.diff(W,a).subs(a,n)/2+u*S.harmonic(-n)+v
 normal=q(32,1819125)*S.Integer(-1)**n
 assert S.Rational(normal*d)==x and S.Rational(normal*2*u)==y
assert S.expand((Out.coeff(e,1)*S.Integer(1091475)/(4*S.pi))-(13167*z3+12326-2850*S.pi**2))==0
assert S.expand((Out.coeff(e,3)*S.Integer(6*1091475)/(4*S.pi))-((182700+13167*S.pi**2)*z3+349866*z5+9446*S.pi**2+1104-8550*S.pi**4))==0
print('all strong Mellin analytic identities and zeta-log moment coefficients checked')
