import sympy as S
from collections import defaultdict
from itertools import permutations
T=S.symbols('t')
def paircount(n,k):
 if n<0 or k<0 or 2*k>n:return 0
 return S.factorial(n)/(2**k*S.factorial(k)*S.factorial(n-2*k))

for r in range(13):
 D=S.gamma(S.Rational(3,2))*S.gamma(S.Rational(1,2))**r/S.gamma(S.Rational(r+3,2))
 scale=(r+1)*S.pi**(S.Rational(3*(r+1),2)-(2*r+2))*D
 for j in range(10):
  P=0
  for k in range(r//2+1):
   q1=paircount(r,k);q2=paircount(r-1,k)
   if not j*q1 and not r*q2:continue
   a=S.Rational(r+1,2)-k
   b=S.Rational(r,2)+j-k
   assert a>0 and b>0
   B=S.gamma(k+1)*S.gamma(b)/S.gamma(k+1+b)
   coeff=S.simplify(scale*S.gamma(a)*B/2**k)
   if j*q1:P+=coeff*j*q1*T**(r-2*k+1)
   if r*q2:P-=coeff*S.Rational(r,2)*q2*(1-T*T)*T**(r-2*k-1)
  target=T**(r+1)
  if j:
   if r%2:target-=S.rf(S.Rational(1,2),j)/S.rf(S.Rational(r+2,2),j)
  else:target-=1 if r%2 else T
  assert S.expand(P-target)==0,(r,j,P,target)

# Independent pure-internal wedge sign from raw primitive linear forms.
def wdg(A,B):
 out=defaultdict(int)
 for a,av in A.items():
  for b,bv in B.items():
   if set(a)&set(b):continue
   sg=(-1)**sum(i>j for i in a for j in b)
   out[tuple(sorted(a+b))]+=sg*av*bv
 return {k:v for k,v in out.items() if v}
for r in range(5):
 block=[(S.Integer(i+2),S.Integer(i*i+3)) for i in range(r+1)]
 yh=(S.Integer(7),S.Integer(11))
 edges=[(0,1),(1,r+2)]
 for j in range(r):edges += [(0,j+2),(j+2,1)]
 pos=[(0,0),*block,yh]
 W={():S.Integer(1)}
 for i,k in edges:
  v=[pos[k][a]-pos[i][a] for a in (0,1)]
  l={}
  for vi,sgn in ((i,-1),(k,1)):
   if vi in (0,r+2):continue
   l[(2*(vi-1),)]=-sgn*v[1]/2
   l[(2*(vi-1)+1,)]=sgn*v[0]
  W=wdg(W,l)
 x=block[0]
 Delta=lambda s,y:(s[0]*y[1]-s[1]*y[0])/2
 expected=(-1)**(r+1)*Delta(x,yh)*S.prod(Delta(a,x) for a in block[1:])
 assert W.get(tuple(range(2*(r+1))),0)==expected
print('130 exact radial/telescoping identities and five pure-internal wedge signs verified')
