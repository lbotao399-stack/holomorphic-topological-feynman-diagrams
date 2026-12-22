import sympy as s,sys,json,hashlib
from pathlib import Path
x,z,k,d,u,r,m0,m1=s.symbols('x z k d u r m0 m1')
raw=Path(sys.argv[1]).read_bytes()
assert hashlib.sha256(raw).hexdigest()=='c181f3112f6b8b165727214f51c9a0273bb06851f09cc71fb8117cb155aeb413'
a=s.Rational(1,2)
R=(m0-2*r*m1)/3
Z=[(m0-R)/a]; M=[m0,m1]
for n in range(1,9):
 Z.append(s.expand(M[n-1]-a*Z[n-1]))
 if n>1:M.append(s.expand(((n-a)*M[n-1]-s.Rational(3,2)*Z[n])/r))
Y=[s.expand((2*Z[0]+r*R)/(s.Rational(5,2)*a))]
for n in range(1,9):Y.append(s.expand(Z[n-1]-a*Y[n-1]))
def integ(P,d=0):
 return sum(coef*[M,Z,Y][d][j] for (j,),coef in s.Poly(P,u).terms())
I=[0,0,0]
for j,L in enumerate(json.loads(raw)):
 U=sum(s.Rational(n,den)*x**i*z**v*k**l for ((i,v,l),n,den) in L)
 P=s.Poly(U.subs({x:1-d*u,z:1-d,k:a}),d)
 A,B,C=(P.nth(j+3+i) for i in range(3))
 W10=s.Rational(3,2)*u-j/r;W11=s.Rational(3,4)*u
 W20=s.Rational(15,8)*u*u-j*u/r+j*(j-1)/r**2-s.Rational(3,2)*j*u/r
 W21=s.Rational(9,8)*u*u-s.Rational(3,4)*j*u/r
 W22=s.Rational(15,32)*u*u
 I[0]+=r**j*integ(A)
 I[1]+=r**j*(integ(B+W10*A)+integ(W11*A,1))
 I[2]+=r**j*(integ(C+W10*B+W20*A)+integ(W11*B+W21*A,1)+integ(W22*A,2))
I=list(map(s.factor,I))
def der(A):return s.factor(s.diff(A,r)-s.diff(A,m0)*m1-s.diff(A,m1)*M[2])
at=lambda A:s.factor(A.subs({m0:1,m1:r/(2*(1-r))}))
c1=-(r+1)/2
assert s.factor(at(I[0]))==0
assert s.factor(at(I[1]+c1*der(I[0])))==0
C2=s.factor(-at(I[2]+c1*der(I[1])+c1*c1*der(der(I[0]))/2)/at(der(I[0])))
assert s.factor(C2-(r-2)/(8*r))==0
print('second phase coefficient:',C2)
