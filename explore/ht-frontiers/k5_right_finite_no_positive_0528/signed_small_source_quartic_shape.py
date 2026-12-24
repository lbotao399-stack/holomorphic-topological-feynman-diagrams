import sympy as S
from math import factorial
u,v,c,s=S.symbols('u v c s', real=True); z=S.symbols('z')
ss=[0,v*c-u*s,v*c+u*s]; cc=[0,u*c+v*s,u*c-v*s]
def avg(f):
 a=0
 for (i,j),coef in S.Poly(S.expand(f),u,v).terms():
  if i%2 or j%2:continue
  a+=coef*S.Rational(factorial(i)*factorial(j),2**(i+j)*factorial(i//2)*factorial(j//2)*factorial((i+j)//2))
 a=S.Poly(S.factor(a),c)
 assert all(i[0]%2==0 for i,t in a.terms())
 return S.factor(sum(t*(1-s*s)**(i[0]//2) for i,t in a.terms()))

zz,j=S.symbols('zz j',real=True)
sc=[0,1+j,1-j]
L=[[2*x*a for x,a in zip(ss,sc)],[4*zz*x*y*a**2 for x,y,a in zip(ss,cc,sc)], [((8*zz**2*y*y-2)*x+S.Rational(8,3)*(1-zz**2)*x**3)*a**3 for x,y,a in zip(ss,cc,sc)]]
w1=[-zz*y*a for y,a in zip(cc,sc)]
w2=[(1-zz**2*y*y/2-(1-zz**2)*x*x)*a*a for x,y,a in zip(ss,cc,sc)]
C0,C1=cc[1]*sc[1],cc[2]*sc[2]
p1=5*zz*(C0+C1)
p2=-S.Rational(5,2)*(sc[1]**2+sc[2]**2)+S.Rational(35,2)*zz**2*(C0*C0+C1*C1)+25*zz**2*C0*C1+5*(1-zz**2)*sum(x*x*a*a for x,a in zip(ss,sc))
k0=(1+2*zz**2)/8
k1=-zz*(2*c*u+2*j*s*v)/2
f02=sc[1]**2+sc[2]**2+2*sc[1]*sc[2]*(c*c-s*s)
f2=((sc[1]**2+sc[2]**2)*(c*c-s*s)+sc[1]*sc[2])*(u*u-v*v)+(sc[1]**2-sc[2]**2)*2*s*c*2*u*v
k2=(1+2*zz**2)*f02/8+f2/8
A2=A3=A4=0
for i in range(3):
 l,k=(i+1)%3,(i+2)%3
 X=[a[i]-(a[l]+a[k])/2 for a in L];Y=[a[l]-a[k] for a in L]
 Q2=X[0]**2/2-5*Y[0]**2/8
 Q3=X[0]*X[1]-5*Y[0]*Y[1]/4
 Q4=X[0]*X[2]+X[1]**2/2-5*(2*Y[0]*Y[2]+Y[1]**2)/8
 Q4+=(1-zz**2)*(X[0]**4/24+X[0]**2*Y[0]**2/4+S.Rational(1,24)*(1-S.Rational(3,2)**4)*Y[0]**4)
 A2+=Q2;A3+=Q3+w1[i]*Q2;A4+=Q4+w1[i]*Q3+w2[i]*Q2
V2=avg(k0*A2);V4=avg(k0*A4+(k1+k0*p1)*A3+(k2+k1*p1+k0*p2)*A2)
u0,q=S.symbols('u0 q')
D=S.factor((V4/V2).subs({s:S.sqrt(u0),j:S.sqrt(q)}))
w=(1-zz**2)**2*(1+2*zz**2);N=S.integrate(w,(zz,0,1))
Mean=S.factor(S.integrate(S.factor(w*D),(zz,0,1))/N)
Corr=S.factor(S.integrate(S.factor(w*(D-Mean)),(zz,0,zz))/N)
ss0=2+4*u0+q*(6-4*u0)
assert S.factor(V2.subs({s:S.sqrt(u0),j:S.sqrt(q)})+ss0*(1+2*zz*zz)/16)==0
M=S.factor(Corr/ss0)
W=S.Poly(S.factor(M/(zz*(1-zz*zz)**3)),zz)
print("D",D)
print("mass matched coeff terms",W.terms())
M0=W.nth(0);M2=W.nth(2)
J=S.Matrix([M0,M2]).jacobian([u0,q]).subs({u0:S.Rational(1,2),q:0})
print("J",J,"det",S.factor(J.det()))

assert J==S.Matrix([[S.Rational(12215,10368),S.Rational(875,5184)],[S.Rational(8575,1728),S.Rational(2275,864)]])
assert S.factor(J.det())==S.Rational(140875,62208)
z1,z2=S.Rational(1,3),S.Rational(2,3)
phi=lambda z:z*(1-z*z)**3
assert phi(z1)*phi(z2)*(z2*z2-z1*z1)*J.det()==S.Rational(70437500,3486784401)
Md=S.factor(M.subs({q:0,u0:S.Rational(1,4)})-M.subs({q:0,u0:S.Rational(1,2)}))
assert S.factor(Md+S.Rational(245,62208)*zz*(1-zz*zz)**3*(282*zz*zz+55))==0
mu=S.factor((D.subs(zz,0)-D.subs(zz,1)).subs(q,0)/(2+4*u0))
assert S.factor(mu-(1544*u0**2-1256*u0-57)/(24*(2*u0+1)**2))==0
assert S.factor(S.diff(mu,u0)-(1400*u0-257)/(6*(2*u0+1)**3))==0
assert 1400*S.Rational(1,4)>257
print("PASS first full small-source shape profile quotient rank and sharp pair separation")
