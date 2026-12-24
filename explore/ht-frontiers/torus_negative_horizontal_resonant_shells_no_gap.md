# Negative-index horizontal fans and closure of all resonant shortest ties

The sole remaining resonant open-shell case after earlier vertical, zero-a, opposite-label and positive horizontal proofs is the horizontal h=(1,0) with companion l=(m,1), m≤−3. The normalization det(h,l)=1 is achieved by choosing the orientation of l; every shortest independent partner must be unimodular. Let t be their normalized reciprocal cosine. The two pairs constitute the whole shortest shell on −1/2<t<1/2. We prove that the summed exact third relative Watson coefficient is strictly negative throughout this **entire** strip for every m≤−3 (including possible zeros of S₂), and verify that both triple endpoints are protected. Combining the preceding results, **every two- or three-pair shortest shell containing any zero or repeated-absolute-value projected labels belongs to a no-gap family**. More precisely, exceptional primitive pair representatives are (1,0), (0,1), (−1,1), and (−2,1); those are exactly the cases n j=0 or n=±j in original source labels (n,j)=(x+y,y).

## Exact sign without field extensions or extrapolation in phase labels

Take Q11=1, b=1/(m²+1−2mt), c=(m−t)b. For h use the corrected horizontal third coefficient (S_{h,3}(b,c)), including the full variance contributions and m2 term. For l use the exact homogeneous distinct-label polynomial at (n,j)=(m+1,1), with complementary projections (1,0). This substitution is valid because m≤−3 has distinct nonzero absolute labels; it is made on the rational integer endpoint polynomial, not on a repetitively labeled phase formula. The complete third relative coefficient is again
`S₃=−N(m,t)/[108 m⁴(1−t²)²]`
where N is **the same explicit polynomial** as in the positive-index horizontal proof. The standalone replay below rederives that equality for symbolic m from the two properly normalized expressions, rather than substituting a negative m into a conclusion confined to m>0.

Write m=−3−u, u≥0; put t=v−1/2, 0≤v≤1. For each u^j coefficient in N use its degree-5 Bernstein coefficients in v. In ascending j their minima are
`4454163/8, 14205987/8, 20038509/8, 4048029/2, 8156277/8, 2615157/8, 520479/8, 7344, 360.`
Positivity of each minimum proves N>0 on the whole closed two-constituent region. In particular no root of the summed S₂ can erase the entire first physical sector on the open seam.

## Actual triple endpoints

Add l+h at t=−1/2 and l−h at t=+1/2. When that third constituent is distinct-label, the complete relative S₂ equals, respectively,
```
4(10m⁶+46m⁵+103m⁴+140m³+119m²+62m+18)/[27m²(m+1)²],
4(10m⁶−14m⁵+23m⁴−12m³+7m²+2m+2)/[27m²(m−1)²].
```
Neither numerator has a rational root by exact polynomial factor/ground-root calculation. At m=−3,t=−1/2 the additional pair l+h=(−2,1) has opposite labels, and that full shell is covered by the already independently checked opposite-label closed fan; do not replace its contribution by a formal limit. All other endpoints in the present negative-index strip use valid distinct-label third constituents. Positive horizontal triples were checked separately. For m=0,−1,−2 the companion is vertical, zero-a, or opposite-label, already protected. This closes the resonant tied-shell cases without asserting that all nonresonant tied shells are covered.

## Exact standalone verification

```python
from itertools import product
import sympy as S
import sys,time
A,B,dx,dy,m,t=S.symbols('A B dx dy m t')
P=216*A**5*dy-648*A**4*B*dy+(216*m-144)*A**4*dx+432*A**3*B**2*dy+(-288*m+576)*A**3*B*dx+(297*m*m+576*m)*A**3*dy+432*A*A*B**3*dy+(-432*m-864)*A*A*B*B*dx+(-873*m*m-1728*m)*A*A*B*dy+(297*m**3+378*m*m)*A*A*dx-648*A*B**4*dy+(864*m+576)*A*B**3*dx+(855*m*m+1728*m)*A*B*B*dy+(-378*m**3-756*m*m)*A*B*dx+(-311*m**4+216*m**3)*A*dy+216*B**5*dy+(-360*m-144)*B**4*dx+(-279*m*m-576*m)*B**3*dy+(81*m**3+378*m*m)*B*B*dx+(-527*m**4-216*m**3)*B*dy+(469*m**5+938*m**4)*dx
terms=S.Poly(P,A,B,dx,dy,m).terms()
terms=[(i,j,x,e,int(c),2-(i+j-(1-x))//2) for (i,j,x,y,e),c in terms]
assert min(5-i-j-e for i,j,x,e,c,r in terms)>=0
def mode(n,j,N,J,t):
 d=n-j; DK=n*J-j*N; h=1-t*t; a=N-t*n;b=J-t*j
 ap=[a**i for i in range(6)];bp=[b**i for i in range(6)];hp=[1,h,h*h]
 F=(15*j*a**3-(6*j+15*n)*a*a*b+(-9*j+6*n)*a*b*b+9*n*b**3)+h*(a*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+b*(33*j*j*n-42*j*n*n+9*n**3))
 G=sum(c*ap[i]*bp[k]*d**e*j**(5-i-k-e)*hp[r]*(a if x else -n) for i,k,x,e,c,r in terms)
 return -F*DK,-G*DK,d
# each per-mode cleared denominator factors 2/(27*d²) for F, 1/(108*d⁴) for G
# compare at common denominators and use s=1−t² to clear the full rational polynomials
def values(x,y,X,Y,t):
 f,g,d=mode(x+y,y,X+Y,Y,t);F,G,D=mode(X+Y,Y,x+y,y,t)
 return f*D**2+F*d**2,g*D**4+G*d**4
def interp_data(k):
 pol=[S.Poly(S.prod(t-j for j in range(k+1) if j!=i)/S.prod(i-j for j in range(k+1) if j!=i),t) for i in range(k+1)]
 return [[p.nth(d) for p in pol] for d in range(k+1)]
data3,data5=interp_data(3),interp_data(5)
def exact(v,d):return S.Poly(sum(sum(a*b for a,b in zip(row,v))*t**i for i,row in enumerate(d)),t)
def moddata(data,p):return [[int(a.p)*pow(int(a.q),-1,p)%p for a in row] for row in data]
primes=[10007,10009];mat=[(moddata(data3,p),moddata(data5,p)) for p in primes]
def degree(v):
 w=v
 while v:
  if len(set(v))==1:return len(w)-len(v) if any(v) else len(w)-len(v)-1
  v=[b-a for a,b in zip(v,v[1:])]
 return -1
def alg(p,r,mats):
 out=[]
 for v,M in zip(r,mats):
  q=[sum(a*(b%p) for a,b in zip(row,v))%p for row in M]
  while q and not q[-1]:q.pop()
  if len(q)-1!=degree(v):return True
  out.append(q)
 f,g=out
 if not f or not g:return True
 while g:
  inv=pow(g[-1],-1,p)
  while len(f)>=len(g):
   k=len(f)-len(g); c=f[-1]*inv%p
   for i,a in enumerate(g):f[i+k]=(f[i+k]-c*a)%p
   while f and not f[-1]:f.pop()
  f,g=g,f
 return len(f)>1
# bounded generation from determinant equation xY-yX=±1.
def oriented(x,y):return x>0 or (x==0 and y>0)
def seamlist(BD):
 import math
 for x in range(1,BD+1):
  for y in range(-BD,BD+1):
   if math.gcd(x,y)!=1 or y==0:continue
   for sign in [-1,1]:
    X0=(-sign*pow(y,-1,x))%x if x>1 else 0
    for X in range(X0 if X0 else x,BD+1,x):
     Y=(sign+y*X)//x
     if abs(Y)<=BD and (x,y)<(X,Y):yield x,y,X,Y
def exceptional(x,y):return not y or not x+y or x+y in [y,-y]


def horizontal(Q):
 c=Q[0,1]/Q[0,0];b=Q[1,1]/Q[0,0]
 f=2*((24*c-61)*b*b+(76*c*c-52*c)*b+52*c**3)/(27*b*(b-c*c))
 g=-(216*b**3*c+1307*b**3+360*b*b*c**3-2119*b*b*c*c+780*b*b*c+1172*b*c**4-1560*b*c**3+780*c**5)/(108*b*(b-c*c)**2)
 return S.factor(f),S.factor(g)
def zero(A,B):
 f=S.Rational(2,27)*(19-9*A*A-6*A*B+15*B*B)
 g=-(-216*A**4+288*A**3*B+432*A*A*B*B-297*A*A-864*A*B**3+378*A*B+360*B**4-81*B*B-469)/108
 return [S.factor(S.factor(v).subs(z*z,1-t*t)) for v in [f,g]]



m,u,v=S.symbols('m u v')
def q(m,T):
 K=S.Matrix([[1,m],[0,1]])
 return K*S.Matrix([[1,T],[T,1]]).inv()*K.T

M=m;q0=1-t*t; a=M+1-t
N0=780*M**6*t**5-1560*M**6*t**3+780*M**6*t+2340*M**5*t**5-780*M**5*t**4-4680*M**5*t**3+1560*M**5*t**2+2340*M**5*t-780*M**5+1560*M**4*t**5-1168*M**4*t**4-3120*M**4*t**3+2561*M**4*t**2+1560*M**4*t-1033*M**4-450*M**3*t**3+360*M**3*t**2-990*M**3*t+216*M**3-360*M**2*t**3+1665*M**2*t**2-1368*M**2*t+495*M**2+1152*M*t**2-1440*M*t+576*M-576*t+360
Nh=(780*a+527)*q0*q0+(495*a*a-774*a+279)*q0+360*a**4-864*a**3+432*a*a+288*a-216
N=S.expand(N0+M**4*Nh)


# Direct normalized symbolic third jet from distinct m+1,1 plus corrected horizontal.
def symbolic_third(n,j,NN,JJ):
 dd=n-j;ddet=n*JJ-j*NN;hh=1-t*t; aa=NN-t*n;bb=JJ-t*j
 value=sum(c*aa**i*bb**k*dd**e*j**(5-i-k-e)*hh**r*(aa if x else -n) for i,k,x,e,c,r in terms)
 return -value/(108*ddet*dd**4*hh**2)
G3=S.factor(horizontal(q(m,t))[1]+symbolic_third(m+1,1,1,0))
assert S.cancel(G3+N/(108*m**4*(1-t*t)**2))==0
P=S.Poly(N.subs(m,-3-u),u)
mins=[]
for j in range(9):
 c=S.Poly(P.nth(j).subs(t,v-S.Rational(1,2)),v)
 mins.append(min(S.factor(sum(c.nth(i)*S.binomial(k,i)/S.binomial(5,i) for i in range(k+1))) for k in range(6)))
assert mins==[S.Rational(4454163,8),S.Rational(14205987,8),S.Rational(20038509,8),S.Rational(4048029,2),S.Rational(8156277,8),S.Rational(2615157,8),S.Rational(520479,8),7344,360]
assert min(mins)>0
# Symbolic endpoint full second coefficients.
def symbolic_second(n,j,NN,JJ,T):
 h=1-T*T;a=NN-T*n;b=JJ-T*j
 F=(15*j*a**3-(6*j+15*n)*a*a*b+(-9*j+6*n)*a*b*b+9*n*b**3)+h*(a*(19*j**3-10*j*j*n-61*j*n*n+52*n**3)+b*(33*j*j*n-42*j*n*n+9*n**3))
 return -2*F/(27*(n-j)**2*(n*JJ-j*NN)*h)
Rminus=10*m**6+46*m**5+103*m**4+140*m**3+119*m*m+62*m+18
Rplus=10*m**6-14*m**5+23*m**4-12*m**3+7*m*m+2*m+2
for sg,R in [(-1,Rminus),(1,Rplus)]:
 T=S.Rational(sg,2)
 F=horizontal(q(m,T))[0]+symbolic_second(m+1,1,1,0,T)+symbolic_second(m+1-sg,1,m+1,1,S.Rational(1,2))
 assert S.cancel(F-4*R/(27*m*m*(m-sg)**2))==0
 assert not S.Poly(R,m).ground_roots()
print(mins)
```

Together with [vertical](torus_vertical_shortest_shells_no_action_gap.md), [zero a-label](torus_zero_a_closed_fan_no_action_gap.md), [opposite labels](torus_opposite_label_closed_fan_no_action_gap.md), and [positive horizontal](torus_positive_horizontal_seams_no_action_gap.md). Independent exact replay passed the Bernstein minima and endpoint checks.
