# Monotonicity of the limiting joint-corner phase roots on two parameter ranges

Use the [complete limiting phase census](FOUR_TERMINAL_JOINT_CORNER_COMPLETE_LIMITING_CENSUS.md). The larger branch crosses the critical parameter analytically; its slope and the slopes of both roots far in the supercritical regime have the following exact bounds. These are statements about the limiting profile, not finite-parameter physical derivative claims.

## Larger limiting root moves right across joint-corner threshold
The statements below are exact. For every η∈[1/12,1/2] the upper branch r_large(η) strictly increases. Below and at η=1/6 it is the sole positive root; above it the larger of two. It crosses the η=1/6 transition smoothly and with positive derivative; the separate exponentially small root is not included. No finite-δ or full η slope claim.

Use S=A+2Bh and the paired moment notation. At this larger root S_r>0: by the already proved global census its crossing is simple, and the sign changes from negative to positive. The exact covariance bound for a=η+1/2 is
0≤h_η=(3/2)Cov(u,−1/(u+a))≤(3/2)Var(u)/a²≤9/(8a²r²).
Here covariance bound follows from the increasing score's Lipschitz constant 1/a², and variance is no greater than the second moment under the reference Gamma(1/2,r) law by the decreasing angular tilt. Use also a/(2ra+3)≤h≤1/(2r) from the positive recurrence.

The following exact four rational boxes locate the larger phase and certify S_η<0 throughout via independent linear (h,h_η) corners. Both A,B are negative at each left face and positive at each right face. In every supercritical slice of these boxes the other root lies below 1/2 by the prior η≤1/2 proof, so the sign-changing root is indeed the larger one.
- η [1/12,1/10], r [4/3,11/5]; min signed face 41/972, min signed derivative coefficient 13459124/59049.
- η [1/10,1/8], r [3/2,9/4]; minima 9/50 and 423549/1250.
- η [1/8,1/4], r [7/4,5/2]; minima 3/16 and 1266363/4096.
- η [1/4,1/2], r [2,27/10]; minima 893/1000 and 64761417/2000000.

For the derivative certificate set Q=2ra+3 and multiply S_η=A_η+2B_η h+2B h_η by positive D=4a²r²Q. The moment h term at its lower and upper corners becomes 8a³r² B_η and 4a²rQ B_η respectively; h_η term becomes either 0 or 9QB. All four corner polynomials are strictly negative by exact Bernstein. Thus implicit differentiation yields dr_large/dη=−S_η/S_r>0 everywhere claimed. Since S is real analytic on r>0, the larger root's continuation is analytic across η=1/6.

### Exact replay
Python 3 and SymPy, no inputs. A cold independent replay matched all face and derivative bounds.
```python
import sympy as s
from fractions import Fraction as F
from itertools import product
from math import comb
r,e,u,v=s.symbols('r e u v')
A=(4*e**2+2*e)*r**3-4*e**2*r**2+(1-10*e-28*e**2)*r+12*e**2-6*e
B=2*e*r**3-2*e*r**2+(1-12*e)*r+6*e-1
a=e+s.Rational(1,2)
Q=2*r*a+3
D=4*a*a*r*r*Q
def bern(P,l,h,x,y):
 l,h,x,y=map(s.Rational,(l,h,x,y))
 pol=s.Poly(P.subs({r:l+(h-l)*u,e:x+(y-x)*v},simultaneous=True),u,v);d=pol.degree_list();co=pol.as_dict()
 return min(sum(co.get((i,j),0)*s.Rational(comb(k,i),comb(d[0],i))*s.Rational(comb(m,j),comb(d[1],j)) for i in range(k+1) for j in range(m+1)) for k,m in product(*(range(n+1) for n in d)))
def gates(l,h,x,y):
 V=[bern(-P,l,l,x,y) for P in (A,B)]+[bern(P,h,h,x,y) for P in (A,B)]
 W=[]
 for i,j in product((0,1),repeat=2):
  H=(4*a*a*r*Q if i else 8*a**3*r*r)*s.diff(B,e)
  W.append(bern(-(D*s.diff(A,e)+H+9*j*Q*B),l,h,x,y))
 return V,W

for x,y,l,h in [('1/12','1/10','4/3','11/5'),('1/10','1/8','3/2','9/4'),('1/8','1/4','7/4','5/2'),('1/4','1/2','2','27/10')]:
 V,W=gates(l,h,x,y)
 assert min(V)>0 and min(W)>0
 print(x,y,'face min',min(V),'parameter min',min(W))
```

## Exact positive parameter slope for both limiting roots on η≥4
This proof uses exact analytic moment bounds and rational polynomial comparisons, not a density atlas. In limiting joint-corner J, both simple positive roots r_left(η), r_right(η) are strictly increasing for all η≥4, lying in (1/3,1/2) and (11/4,13/4), respectively. In view of the already verified large-η expansion, they approach √2−1 and 3 strictly from below. No slope claim for η<4 or finite δ.

Use e=1/η, a=η+1/2 and S=Abar+2Bbar h as in the all-supercritical note. Normalized moment h satisfies 1/(2r+3/a)≤h≤1/(2r) and −3/(4r²)≤h_r≤0. The exact derivative in a is h_a=(3/2)Cov(u,−1/(u+a))>0. The score g(u)=−1/(u+a) is increasing and Lipschitz constant ≤1/a². Using independent copies gives Cov(u,g(u))≤Var(u)/a². Since da/de=−1/e², ae≥1 and Var(u)≤3/(4r²), this proves −9/(8r²)≤h_e≤0, all finite η. The bounds are on partial derivatives at fixed r, not total derivatives along a root.

The first 20 exact rational gates repeat the sign and phase derivative arguments with tighter windows valid at e∈[0,1/4]. Abar and Bbar/e are positive on [0,1/3] and for r≥13/4; Abar and rAbar+Bbar are negative on [1/2,11/4]; all four phase derivative corners are strictly negative on the first window, positive on the second. Minimum exact rational margin 11/144. For the eight new gates use Q=2r(2+e)+6e>0, so h_lower=(2+e)/Q and h_upper=1/(2r). After multiplying S_e=Abar_e+2Bbar_e h+2Bbar h_e by r²Q, the h term at its two corners is respectively 2r²(2+e)Bbar_e or rQ Bbar_e; the h_e contribution at its corners is 0 or −(9/4)Q Bbar. Every such corner is strictly negative in the left root window and strictly positive in the right root window (minimum signed Bernstein coefficient 400/729). Hence S_e and S_r share a strict sign at each root. The implicit formula dr/de=−S_e/S_r yields strict negativity, or dr/dη>0. This argument bounds moments independently, which is valid for the affine expressions used; no approximate root is used.

### Standalone exact checker, no inputs
```python
import sympy as s
from fractions import Fraction as F
from math import comb
from itertools import product
r,e,u,v=s.symbols('r e u v')
A=4*(r**3-r**2-7*r+3)+e*(2*r**3-10*r-6)+e**2*r
B=e*(2*r**3-2*r**2-12*r+6)+e**2*(r-1)
C=s.cancel(B/e)
lo,hi,mid,top=map(s.Rational,('1/3','1/2','11/4','13/4'))
P=[]
for z,l,h in [(A,0,lo),(C,0,lo),(-A,hi,mid),(-r*A-B,hi,mid)]:
 P.append((z,l,h))
for rr,hh,sg in [(lo,hi,-1),(mid,top,1)]:
 for a,b in product((0,1),repeat=2):
  P.append((sg*(r*r*s.diff(A,r)+a*r*s.diff(B,r)-s.Rational(3,2)*b*B),rr,hh))
for z in [A,C]:
 for c in s.Poly(z.subs(r,top+u),u).all_coeffs():
  P.append((c,0,0))
def br(z,l,h,M):
 Q=s.Poly(z.subs({r:l+(h-l)*u,e:v/M},simultaneous=True),u,v)
 a=Q.as_dict();d=Q.degree_list()
 return list(sum(a.get((i,j),0)*s.Rational(comb(k,i),comb(d[0],i))*s.Rational(comb(m,j),comb(d[1],j)) for i in range(k+1) for j in range(m+1)) for k,m in product(*(range(n+1) for n in d)))


Q=2*r*(2+e)+6*e
for l,h,sg in [(lo,hi,-1),(mid,top,1)]:
 for z,t in product((0,1),repeat=2):
  H=(r*Q if z else 2*r*r*(2+e))*s.diff(B,e)
  W=sg*(r*r*Q*s.diff(A,e)+H-s.Rational(9,4)*t*Q*B)
  P.append((W,l,h))

V=[min(br(z,l,h,s.Rational(4))) for z,l,h in P]
assert len(V)==28 and min(V[:20])==F(11,144) and min(V[20:])==F(400,729)
print('PASS 20 phase gates and 8 parameter derivative gates')
```
