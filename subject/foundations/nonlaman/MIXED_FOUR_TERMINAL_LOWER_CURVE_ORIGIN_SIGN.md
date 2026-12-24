# The original source is positive at zero phase throughout the lower constant curve

For every **finite** b∈(1,7/5), at the actual lower crossing t=t_l(b), H(b,t,0)>0. On this curve both tails are strictly negative (far left by C=0 and the exact next negative Watson coefficient, far right by the finite nonzero top mark). Consequently there is at least one negative and one positive finite real root at every such b. By the general four-root cap for C≤0, the only possibilities for total real root multiplicities on the two respective open half-lines are (1,1), (1,3), (3,1). In particular there is no root at ξ=0, and the statement does not yet eliminate a four-root sector. This is for all finite ratios on the lower curve, not just the two ends.

## Exact polynomial sign

Use F=mathcalH/(b²√L(0)) so sign F(0)=sign H(0). As in the zero-phase moment reduction for the upper curve, remove the single positive tilted zeroth arcsine moment and substitute m=−A_poly/B_poly only on C=0. The lower crossing is on the **positive** B_poly branch. The rational F(0) has denominator −288 b t(b−1)(t+1) B_poly, hence negative. Put h=b−1, y=(1−t)/h. After substitution the numerator factors as h⁴(y+1) times
P=117h⁵y⁴+264h⁴y⁴−300h⁴y³+72h³y⁴−268h³y³+80h³y²−672h²y⁴+568h²y³−408h²y²−16h²y+144hy⁴+1200hy³−800hy²+48hy−16h−288y³−96y²+160y−32.
The physical chart from the exact lower-curve classification has 0<h<2/5, 1/4<y≤3, and 0<hy<1. For y≤5/2 use the five rational y intervals between 1/4,1/3,1/2,1,2,5/2 and h in [0,2/5]. The tensor Bernstein coefficients of P are nonpositive with some strictly negative on each full chart. Along both y edges of each chart the univariate h coefficients satisfy the same condition, proving strict negativity at every physical h>0, h<2/5. For 5/2≤y≤3 use W=hy, so 0<W<1, and the polynomial y P(W/y,y) has the same nonpositive coefficient signs, including the two y edges. This second chart respects t>0 rather than mistakenly extending through negative pin t. Thus P<0, giving F(0)>0 everywhere on the actual lower curve. The exact symbolic and Bernstein replay passes all signs.

The tail conclusion uses the previously proved universal finite constant escape expansion; at C=0 its s^-3/2 asymptotic coefficient is strictly negative for every finite separated pin. The total multiplicity on each half-line is odd because the endpoint signs differ and there are finitely many analytic zeros, while the general global cap is four. No inference about root signs for off-curve pins is made.

## Exact symbolic replays

Run each block separately with Python and SymPy.

```python
import sympy as s
from sympy.polys.rings import ring
r,Tau,bs=s.symbols('r tau b');K=s.QQ.frac_field(r,Tau,bs);R,y,E=ring('y,E',K)
rr=K.gens[0];sc=K.convert
a=K.one;b=K.gens[2];c=1/K.gens[1];P=1+sc((a+b)/(c-a))*rr;k0=sc((a+b)/2)*(1-rr)
def jet(i,j,sg):
 def mul(z,w):return R.from_dict({(a,b):h for (a,b),h in (z*w).items() if a<=i and b<=j})
 def bp(u,p):
  out=R.zero;z=R.one
  for n in range(i+j+1):
   out+=sc(s.binomial(p,n))*z;z=mul(z,u)
  return out
 kap=mul((b*(a+b)+a*y+E*y)*(1-rr)/(2*b),bp((y-E)/(2*b),-1))-k0
 q=s.Rational(-5,2) if sg=="C" else s.Rational(-3,2)
 F=mul(bp(-y*rr/(c-b),s.Rational(1,2)),bp((-E/(b-a)+E*y*rr/((b-a)*(c-a)))/P,s.Rational(1,2)))
 F=mul(F,bp((y-E)/(2*b),q))
 if sg=="C":F=mul(F,-(b*b-a*a+E*y)*(1-rr)**2/(2*b))
 else:F=-F/2
 out=[K.zero]*(i+j+2)
 for l in range(i+j+1):
  z=F.get((i,j),K.zero)/sc(s.factorial(l))
  if sg=="C":out[l]+=z
  else:out[l]+=(1+2*l)*z;out[l+1]+=2*k0*z
  F=mul(F,kap)
 return out
def coeffs(n):
 ts=[]
 for j,cf in [(n,-s.Rational(4*n*n+8*n+3,3)), (n+1,-(4+s.Rational(8,3)*n)*b*b*(n+1)), (n+2,-s.Rational(4,3)*b**4*(n+1)*(n+2))]:
  if j>0:ts.append((j-1,j,'C',cf))
 ts.append((n,n,'H',s.Rational(2,3)*b*b))
 if n>0:ts.append((n-1,n-1,'H',s.Rational(2,3)))
 V=[K.zero]*(2*n+5)
 for i,j,t,af in ts:
  for l,z in enumerate(jet(i,j,t)):V[l]+=sc(af)*z
 assert not V[-1]
 return [s.factor(x.as_expr()) for x in V[:-1]]






x,t=s.symbols('x t');V=[s.factor(v.subs(Tau,t/bs)) for v in coeffs(0)]
L=(bs+bs*t-(bs+1)*t*x)/(bs-t);P=x*(1-x)*L

q=(bs+1)*t/(bs*(1+t));ps=[2,2,1,0]
Qs=[s.Poly(s.cancel((1-t)*v.subs(r,1-x)*(2/(1+bs))**j/bs**2*(1-q*x)**p),x) for j,(v,p) in enumerate(zip(V,ps))]
AP=bs*(bs-1)*(bs*t*t+10*bs*t-7*bs+5*t*t-2*t-7)
BP=-bs**3*t*t-2*bs**3*t-bs**3-12*bs**2*t*t+10*bs**2*t+6*bs**2+15*bs*t*t-18*bs*t+7*bs+10*t*t-14*t
m=s.symbols('m')
M=[s.S(1),m]
for k in range(12):
 M.append(s.factor(((k+1)*(1+q)*M[k+1]-(k+s.Rational(1,2))*M[k])/((k+s.Rational(3,2))*q)))
J=[s.factor((1-q*m)/(1-q))]
for k in range(12):J.append(s.factor((J[k]-M[k])/q))
def moment(k,p):
 if p==1:return M[k]
 if p==0:return M[k]-q*M[k+1]
 return J[k]
fs=[]
for n in range(4):
 f=s.factor(sum(s.factorial(n)/s.factorial(n-j)/(n+1)*v*moment(k+n-j,p) for j,(p,U) in enumerate(zip(ps,Qs)) if j<=n for (k,),v in U.terms()))
 fs.append(f)
G=[s.factor(sum(s.binomial(n,j)*(-1)**(n-j)*fs[j] for j in range(n+1)).subs(m,-AP/BP)) for n in range(4)]


h,y=s.symbols('h y')
N=s.fraction(s.factor(G[0]))[0]
P=s.factor(N.subs({bs:1+h,t:1-h*y}))


from fractions import Fraction as F
from math import comb
W=s.symbols('W')
P=s.cancel(P/(h**4*(y+1)))
def bb(expr,vars,box):
 poly=s.Poly(expr,*vars);n,m=poly.degree_list(); aa={i:F(z) for i,z in poly.terms()}
 def mat(n,o,p):
  return [[sum(F(comb(j,k)*comb(i,k),comb(n,k))*o**(j-k)*(p-o)**k for k in range(min(i,j)+1)) for j in range(n+1)] for i in range(n+1)]
 U=mat(n,*map(F,box[0]));V=mat(m,*map(F,box[1]))
 B=[[sum(U[i][k]*aa.get((k,j),0) for k in range(n+1)) for j in range(m+1)] for i in range(n+1)]
 return [sum(V[j][k]*B[i][k] for k in range(m+1)) for i in range(n+1) for j in range(m+1)]

rows=[(F(1,4),F(1,3)),(F(1,3),F(1,2)),(F(1,2),F(1)),(F(1),F(2)),(F(2),F(5,2))]
for l,u in rows:
 B=bb(P,(h,y),[(0,F(2,5)),(l,u)])
 assert max(B)<=0 and min(B)<0
 for g in (l,u):
  C=bb(P.subs(y,g),(h,y),[(0,F(2,5)),(0,1)])
  assert max(C)<=0 and min(C)<0
 print(l,u,'strict in physical h',flush=True)
Q=s.cancel(y*P.subs(h,W/y))
assert s.denom(Q)==1
for l,u in [(F(5,2),F(3))]:
 B=bb(Q,(W,y),[(0,1),(l,u)])
 assert max(B)<=0 and min(B)<0
 for g in (l,u):
  C=bb(Q.subs(y,g),(W,y),[(0,1),(0,1)])
  assert max(C)<=0 and min(C)<0
 print(l,u,'strict in physical W',flush=True)
# Check denominator of G0 has exactly one BP factor and all other factors positive.
N,D=s.fraction(s.factor(G[0]))
assert s.cancel(D/(-288*bs*t*(bs-1)*(t+1)*BP))==1
print('F0>0 throughout finite lower constant curve')
```
