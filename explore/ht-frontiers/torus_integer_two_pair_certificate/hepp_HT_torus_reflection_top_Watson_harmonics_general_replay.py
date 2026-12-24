
import sympy as s
from functools import lru_cache
p,q,P2,Q2,M=s.symbols('p q P2 Q2 M',real=True)
n,j=(p+q)/2,(p-q)/2
def conv(a,b,k):
 out=[0]*(k+1)
 for r,c in enumerate(a):
  for t,d in enumerate(b[:k+1-r]):out[r+t]+=c*d
 return list(map(s.expand,out))
def inv(poly,k):
 out=[s.S.One/poly[0]]
 for pos in range(1,k+1):
  out.append(s.expand(-sum(poly[i]*out[pos-i] for i in range(1,min(pos+1,len(poly))))/poly[0]))
 return out
def src(a):
 typ=abs(a); sig=1 if a>0 else -1
 return sig*(n if typ==1 else j),sig*(Q2/2 if typ==1 else -Q2/2)
def dot(a,b):
 return (1 if a*b>0 else -1)*(M if abs(a)==abs(b) else (P2-Q2)/4)
factors=[p,q,p+q,p-q]
def identify(z):
 for i,v in enumerate(factors):
  if s.expand(z-v)==0:return i,1
  if s.expand(z+v)==0:return i,-1
 raise ValueError(z)
def finish(k):
 L=s.prod(v**(k+1) for v in factors)
 totalnum=0
 for group,I in [([1,2,-2],2),([2,1,-1],1)]:
  for a in group:
   a0,ad=src(a); i0,_=src(I); z=[b for b in group if a!=b]
   Hn=[2*v for v in conv([q,-ad],[i0,-dot(a,I)],k)]
   H=conv(conv(Hn,inv([-1,2*a0,-M],k),k),inv([3,2*a0,-M],k),k)
   b0,_=src(z[0]);c0,_=src(z[1]);i1,s1=identify(a0-b0);i2,s2=identify(a0-c0)
   d1,d2=M-dot(a,z[0]),M-dot(a,z[1])
   assert i1!=i2
   for i in range(k+1):
    for jj in range(k+1-i):
     powers=[k+1]*4; powers[i1]-=i+1;powers[i2]-=jj+1
     quot=s.prod(a**v for a,v in zip(factors,powers))
     totalnum+=-2*(-1)**(k//2)*(s1**(i+1)*s2**(jj+1))*H[k-i-jj]*d1**i*d2**jj*quot
 aa=inv([9,0,-6*M-4*n*n,0,M*M],k-2)
 bb=inv([9,0,-6*M-4*j*j,0,M*M],k-2)
 totalnum+=L*8*q*p*(-1)**((k-2)//2)*conv(conv([3,0,-M],aa,k-2),bb,k-2)[k-2]
 totalnum=s.expand(totalnum.subs(M,(P2+Q2)/4))
 print('numerator size',k,len(totalnum.args),flush=True)
 # Work modulo physical projection relation, using even q powers and q² = Q2*(1-p²/P2).
 rel=P2*q*q-Q2*(P2-p*p)
 nr=s.rem(totalnum,rel,q); dr=s.rem(s.expand(L),rel,q)
 result=s.factor(s.cancel(nr/dr))
 print('result',k,result,flush=True)
 return result
R2,R4,R6=[finish(k) for k in [2,4,6]]
def eqmod(w):
 num=s.fraction(s.cancel(w))[0]
 return s.rem(num,P2*q*q-Q2*(P2-p*p),q)==0
C=p*p/P2
assert eqmod(R2+104*p*q/27)
assert eqmod(R4-2*p*q*(-369*P2+599*Q2+968*(P2-Q2)*C)/243)
assert eqmod(R6+p*q*(3267*P2**2-15366*P2*Q2+7599*Q2**2+(-21900*P2**2+87440*P2*Q2-30564*Q2**2)*C+8744*(3*P2-Q2)*(P2-3*Q2)*C**2)/2187)
R_square=s.Rational(1,2)*s.Rational(242,243)*80*300*2*(-s.Rational(24,25))
assert R_square==-s.Rational(619520,27)
R_hex=-s.Rational(3,2)*s.Rational(1093,8748)*s.sqrt(700*s.Rational(28,3))*(2100-s.Rational(28,3))*(700-28)*3*180*s.sqrt(3)/343
assert s.simplify(R_hex)==-s.Rational(1566924800,27)
print('general physical top-harmonic identities and fixture coefficients verified')

