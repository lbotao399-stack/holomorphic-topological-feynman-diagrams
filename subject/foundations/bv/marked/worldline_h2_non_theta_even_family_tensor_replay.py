from collections import defaultdict
def w(A,B):
 C=defaultdict(int)
 for a,u in A.items():
  for b,v in B.items():
   if set(a)&set(b):continue
   s=(-1)**sum(i>j for i in a for j in b)
   C[tuple(sorted(a+b))]+=s*u*v
 return {a:u for a,u in C.items() if u}
def edge(v,D):
 ans=defaultdict(int)
 for j,x in enumerate(v):
  if not x:continue
  z={():(-1)**j*x}
  for k in range(len(v)):
   if j!=k:z=w(z,D[k])
  for a,y in z.items():ans[a]+=y
 return {a:x for a,x in ans.items() if x}

import sympy as S
from itertools import permutations
def e(K,i):return [int(j==i) for j in range(K)]
def sub(a,b):return [x-y for x,y in zip(a,b)]
def compose(H,coeff,v):
 K=H+1
 W={():1}
 for c,X in zip(coeff,v):
  D=[{(K*i+j,):q for i,q in enumerate(c) if q} for j in range(K)]
  W=w(W,edge(X,D))
 return W.get(tuple(range(K*len(coeff[0]))),0)

# H2 long path internal primitive wedge, independent of normalized scalar formula.
H=2;K=3
cs=[(1,0,0),(0,1,0),(-1,-1,1)]
uy=e(K,2);u1=e(K,0);u2=e(K,1)
out={():1}
for c,v in zip(cs,[u1,u2,sub(sub(uy,u1),u2)]):
 cov=[{(K*k+j,):t for k,t in enumerate(c) if t} for j in range(K)]
 out=w(out,edge(v,cov))
coef=out[tuple(range(6))]
assert coef in (-1,1)
# Degree-2 centered signed source rank, and exact degree-3 shape cancellation.
a,b,c,d=S.symbols('a b c d')
xs=(a,b,c,d); p=[(a,b),(c,d),(-a-c,-b-d)]
def alt(f):
 out=0
 for i,j,k in permutations(range(3)):
  sig=(-1)**((i>j)+(i>k)+(j>k))
  out+=sig*f.xreplace(dict(zip(xs,(*p[i],*p[j]))))
 return S.expand(out)
from itertools import combinations_with_replacement
B2=[alt(S.prod(v)) for v in combinations_with_replacement(xs,2)]
mons=set().union(*(S.Poly(f,*xs).monoms() for f in B2))
assert S.Matrix([[S.Poly(f,*xs).coeff_monomial(m) for m in mons] for f in B2]).rank()==1
l,m,Y,Z=S.symbols('l m Y Z')
for fs in combinations_with_replacement(xs,3):
 f=alt(S.prod(fs))
 g=S.expand((S.diff(f,a,d)-S.diff(f,b,c)).subs({a:(l-S.Rational(1,3))*Y,b:(l-S.Rational(1,3))*Z,
                      c:(m-S.Rational(1,3))*Y,d:(m-S.Rational(1,3))*Z}))
 assert S.integrate(g,(m,0,1-l),(l,0,1))==0
# Gamma/volume/angular factors on the sphere, independent from branch formula proof.
G=S.gamma(S.Rational(5,2))
sphere=2*S.pi**S.Rational(5,2)/G
Ypref=-4*G*sphere/2
length3=(-1)**3*4**2*coef*S.pi**5*S.gamma(S.Rational(1,2))/(2*2)
assert S.simplify(length3**2-16*S.pi**11)==0
Hb=-8*S.pi**11
Ux=Ypref*length3**2*Hb*(S.Rational(3,35)*S.Rational(4,15)+S.Rational(2,35)*S.Rational(8,15))
Uy=Ypref*length3**2*Hb*(S.Rational(2,35)*S.Rational(2,3))
assert S.simplify(Ux-S.Rational(2048,75)*S.pi**S.Rational(49,2))==0
assert S.simplify(Uy-S.Rational(2048,105)*S.pi**S.Rational(49,2))==0
fixed=[(0,1),(0,3),(3,2),(2,4),(4,1),(2,5),(5,1),(0,6),(6,7),(7,1),(0,8),(8,9),(9,1)]
dseq=sorted(sum(k in e for e in fixed) for k in range(10))
assert dseq==[2]*7+[3,4,5]
assert len(set(map(lambda e:tuple(sorted(e)),fixed)))==13
assert sum(i>j for i,j in fixed)==5
print('long path raw sign',coef,'fixed path orientation tensor checks +2048/75 x, +2048/105 y times kappa_i')

# Family of p long arms: independent beta moments, Euler degrees and logical graph distinction.
for p0 in range(31):
 n=5+2*p0; ed=7+3*p0
 assert 2*ed+1==3*n and ed-n==2+p0
 E1=[(0,1),(0,3),(3,2),(2,4),(4,1),(2,5),(5,1)]
 for i in range(p0):
  a=6+2*i;b=7+2*i
  E1 +=[(0,a),(a,b),(b,1)]
 assert len({tuple(sorted(t)) for t in E1})==ed
 assert sum(a>b for a,b in E1)==3+p0
 if p0>=2:
  deg=[sum(i in t for t in E1) for i in range(n+1)]
  assert sorted(deg)[-3:]==[3,p0+2,p0+3]
 if p0%2:continue
 half=S.Rational(p0,2)
 # t on S^4 has density 3(1-t^2)/4.  A complex transverse component carries half of 1-t^2.
 mom= S.Rational(3,4)*S.beta(half+S.Rational(3,2),2).rewrite(S.gamma)
 mix= S.Rational(3,8)*S.beta(half+S.Rational(1,2),3).rewrite(S.gamma)
 X=Ypref*length3**p0*Hb*(mom*S.Rational(4,15)+mix*S.Rational(8,15))
 Y=Ypref*length3**p0*Hb*(mix*S.Rational(2,3))
 power=S.Rational(11*p0+27,2)
 assert S.simplify(X-128*4**p0*S.pi**power/(5*(p0+1)*(p0+3)))==0
 assert S.simplify(Y-128*4**p0*S.pi**power/((p0+1)*(p0+3)*(p0+5)))==0
 assert S.simplify(Y/X-S.Rational(5,p0+5))==0
print('family: 16 exact even-p normalized x,y tensor pairs and 31 graph/rank counts')
