import pickle,sys,sympy as S
from collections import Counter
from math import factorial
from fractions import Fraction as F
r=pickle.load(open(sys.argv[1],'rb'));x,y,z=S.symbols('x y z');ii=S.I; u0=ii;b0=-(1+ii)/2
def g(n):
 if n==0:return F(1)
 return (n-F(1,2))*g(n-1) if n>0 else g(n+1)/(n+F(1,2))
for w in (0,2):
 B=S.sqrt(2)*((1-ii)*y/2+ii*z if w==0 else ii*x-(1+ii)*y/2)
 D=-(1+ii)*x/2+ii*y+(1-ii)*z/2-ii
 coord=(S.sqrt(2),y,z) if w==0 else (x,y,S.sqrt(2))
 out=0
 count=0
 histogram=Counter()
 for (i,j,k,l,m,n,p,q,K,L),c in r.items():
  if 2*(2*(i+j+k)-(i,j,k)[w]+3*p+2*q)+min(2*(K+L),9)-43!=(2 if w==0 else 0):continue
  assert K+L>=6
  count+=1
  histogram[K+L]+=1
  c*=F(factorial(5-K)*factorial(5-L))*g(K+L-5)/g(7)
  out+=c*(1+ii)**(K-L)*ii**(i+l)*b0**(j+m)*coord[0]**i*coord[1]**j*coord[2]**k*B**p*D**q
 assert count==(32 if w==0 else 74)
 assert histogram==({6:20,7:12} if w==0 else {6:56,7:18})
 assert min(sum((i,j,k))-(i,j,k)[w]+p for i,j,k,l,m,n,p,q,K,L in r)==5
 if w==0:
  want=z*32*(-1+ii)/3465*(y+z*(-1+ii))**4*(y+z*(6-6*ii)/13)
 else:
  want=32*S.sqrt(2)*(224-224*ii)/45045*(x+y*(-1+ii)/2)**4*(x-y*(S.Rational(3,28)+ii/56))
 assert S.expand(out-want)==0
 assert S.expand(out.subs({x:1,y:1,z:1}))!=0
 assert S.simplify(D.subs({x:1,y:1,z:1})+ii)==0
 assert S.simplify(B.subs({x:1,y:1,z:1})-((1 if w==0 else -1)+ii)/S.sqrt(2))==0
 assert min(2*(2*(i+j+k)-(i,j,k)[w]+3*p+2*q)+min(2*(K+L),9)-43 for i,j,k,l,m,n,p,q,K,L in r)==(2 if w==0 else 0)
print('PASS: exact valuations, bright-normal margins and both leading polynomials, branch gaps and nonzero compact anchors')
