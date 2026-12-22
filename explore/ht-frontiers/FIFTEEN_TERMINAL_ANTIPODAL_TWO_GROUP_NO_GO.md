# N15 antipodal pole hierarchy and global no-go on a two-group tuning path

Use the N15 odd one-height tree in the antipodal boundary regime. The exposed +i is direct and −i is subdivided, so d=1, k=7, β=4. The twelve inactive pins have one direct and eleven subdivided attachments, total Dirichlet shape A=7. In this note K_n=κ_n/E[v^(n/2)] with v∼Beta(7/2,1/2), so signs and zeros agree with the exact moment compiler of [the exact moment criterion](ODD_ANTIPODAL_LEADING_LOG_MOMENT_CRITERION.md).

## Global obstruction on the grouped path

Take one positive path slope +13x (shape 1/2) and group all eleven remaining inactive pins at slope −x (shape 13/2), x>0. Then E[V]=0 exactly, so K₁=0. The positive path share Z has Beta(1/2,13/2), and U=u+(w−u)Z, V=x(14Z−1), u=√(1+x²), w=√(1+169x²). Write M_{r,s}=E[U^rV^s]. The grouped K₃ is
−M_{2,1}+M_{1,2}−M_{0,3}/2+M_{1,0}/8−(3/16)M_{0,1}.
Here M_{0,1}=0, and the radial beta moment ratio of E[v^(1/2)(1−v)] to E[v^(3/2)] is 1/8. The exact Dirichlet cubic moments give
504 K₃=9 S_U+[−13x(w−u)+91x²]S_U+(169w+13u)x²−3276x³,
S_U=(w+13u)/2.
For example the general third mixed moments with E[V]=0 are (A)_3 E[VU²]=2[S_{VU}S_U+S_{VU²}], (A)_3 E[V²U]=S_{V²}S_U+2S_{V²U}, and (A)_3 E[V³]=2S_{V³}, where S_g is the Dirichlet-shape-weighted sum of g over pin slopes and their inverse-real-part coordinate. Substitution of the two group shapes gives the displayed formula.

Let r=u/x, s=w/x, z=r+s>14 and v=x^−2=r²−1. Since s²−r²=168, write r=(z−168/z)/2 and s=(z+168/z)/2. Dividing the K₃ expression by x³ gives 504 K₃/x³=F, where
2F=9v(s+13r)+429s+1209r+156v−156rs−8580.
The polynomial 16z³F in z−14 has ascending coefficients
[−83900544,−18345600,10456992,3691968,316008,10584,126].
These follow by substituting 4v=(z−168/z)²−4 into 2F. There is exactly one positive root of this polynomial: the ascending signs change once, the constant is negative, and the leading coefficient is positive. Because x↦z is a bijection from (0,∞) onto (14,∞), the grouped path has exactly one K₃ zero globally.

An exact rational bracket for that zero is I=[33898/100000,33900/100000]. The grouped interval checks give
K₃(left)∈(1,2)·10^−5, K₃(right)∈(−2·10^−5,−9·10^−6),
K₅(I)⊂(−11/10,−109/100), K₃′(I)⊂(−133/100,−131/100).
For replay, use the 96-bit rational square-root and interval arithmetic of [the N11 moment proof](ELEVEN_TERMINAL_ANTIPODAL_TWO_MOMENT_LOG.md), now with u,w as above and the exact moment
M_{r,s}=x^s Σ_{i≤r,j≤s} binom(r,i)binom(s,j) u^(r−i)(w−u)^i (−1)^(s−j)14^j (1/2)_(i+j)/(7)_(i+j).
The same K_n finite sum used there has radial ratio (1/2)_a/((7+n−2a)/2)_a; for K₃′ use the compact cubic formula above and the dual interval product rule of [the N11 derivative certificate](ELEVEN_TERMINAL_ANTIPODAL_TRANSVERSE_TUNING.md). Exact BigInt comparison verified all four rational intervals. Thus the only possible grouped K₁=K₃ tuning has K₅≠0. This rules out a leading logarithm on the entire grouped two-slope path; it is not a no-go for other slope arrangements.

## Distinct physical simple pole and transverse detuning

Keep the inactive direct pin at −x and the positive inactive path at +13x. Split the other ten inactive paths into slopes −x+jη, j=±1,…,±5, η=10^−14. The split preserves the slope balance and K₁=0 exactly. On the shared angular simplex |ΔU|,|ΔV|≤5η, and grouped and split U,V have absolute value below 5 on I. A mixed moment through degree five changes by at most 15625η by telescoping. The sum of absolute K_n coefficients is at most 900 for n=3,5 (as in the N11 certificate), so the above K₃ signs and strict K₅ negativity persist. For derivatives of moments through degree three, |U′|,|V′|≤13 and |ΔU′|,|ΔV′|≤5η, giving a telescoping change at most 3[5·25+13·2·5·5]η=2325η. Thus the grouped derivative bound persists within (−27/20,−13/10). The physically distinct path has a unique transverse zero of K₃ on I and K₅<0 there.

The leading phase-normalized physical singularity follows the exact moment criterion. If κ₁≠0 the leading pole is order three; if κ₁=0 but κ₃≠0 it is order two; if both vanish but κ₅≠0 it is simple. In the last case the Vandermonde coefficient (b−k)_k with b=13/2 is negative, so with κ₅<0 the simple pole has positive coefficient in the √σ-normalized convention, independently of the fixed physical orientation factor. A genuine leading log would require an additional κ₅=0 and then κ₇≠0, which cannot occur near the stated tuning. An independent shift y of the positive path slope gives K₁=−y/14, hence the first two moment coordinates and the order-three/order-two pole coefficients are transverse at the physical tuning (the same rank-two argument as for N11). The odd physical height prefactor ℓ=−σ and the direct chord are nonzero, so this hierarchy survives restoring the unstripped channel. No claim of global N15 impossibility, third-equation transversality on an unknown locus, or differential rank is made.

## Exact standalone interval and polynomial replay

```python
from fractions import Fraction as F
from math import isqrt, comb
def A(P,Q):return (P[0]+Q[0],P[1]+Q[1])
def M(P,Q):
 v=[a*b for a in P for b in Q];return min(v),max(v)
def N(P):return (-P[1],-P[0])
def rec(P):assert P[0]>0;return (1/P[1],1/P[0])
def C(n):return ((F(n),F(n)),(F(0),F(0)))
def a(P,Q):return A(P[0],Q[0]),A(P[1],Q[1])
def m(P,Q):return M(P[0],Q[0]),A(M(P[0],Q[1]),M(P[1],Q[0]))
def pow(P,n):
 r=C(1)
 for _ in range(n):r=m(r,P)
 return r
D=2**96
def sqr(P):
 lo,hi=P[0]; val=F(isqrt(lo.numerator*D*D//lo.denominator),D),F(isqrt(hi.numerator*D*D//hi.denominator)+1,D)
 return val, M(P[1],M((F(1,2),F(1,2)),rec(val)))
X=((F(33898,100000),F(33900,100000)),(F(1),F(1)))
U=sqr(a(C(1),pow(X,2)))
W=sqr(a(C(1),m(C(169),pow(X,2))))
G=a(W,m(C(-1),U))
E=[F(1)]
for n in range(1,8):E.append(E[-1]*F(2*n-1,2*(n+6)))
def MOM(r,s):
 v=C(0)
 for i in range(r+1):
  for j in range(s+1):
   z=comb(r,i)*comb(s,j)*(-1)**(s-j)*14**j*E[i+j]
   v=a(v,m(C(z),m(pow(U,r-i),pow(G,i))))
 return m(v,pow(X,s))
def rising(a,n):
 v=F(1)
 for j in range(n):v*=a+j
 return v
def nb(a,n):
 v=F(1)
 for j in range(n):v*=F(a-j,j+1)
 return v
def setrange(l,h):
 global X,U,W,G
 X=((F(l,100000),F(h,100000)),(F(1),F(1)))
 U=sqr(a(C(1),pow(X,2)));W=sqr(a(C(1),m(C(169),pow(X,2))));G=a(W,m(C(-1),U))
def K(n):
 res=C(0)
 for h in range(n+1):
  for aa in range(h//2+1):
   q=h//2
   v=rising(F(1,2),q)/rising(F(1),q)*(-1)**(n-2*aa)*nb(-h,n-h)*comb(h,2*aa)*rising(F(1,2),aa)/rising(F(7+n-2*aa,2),aa)
   res=a(res,m(C(v),MOM(n-h,h-2*aa)))
 return res
checks=[(3,33898,33898,0,F(1,10**5),F(2,10**5)),(3,33900,33900,0,F(-2,10**5),F(-9,10**6)),(5,33898,33900,0,F(-11,10),F(-109,100)),(3,33898,33900,1,F(-133,100),F(-131,100))]
for n,l,h,d,lo,hi in checks:
 setrange(l,h); y=K(n)[d]
 assert lo<y[0]<=y[1]<hi,(n,l,h,d,float(y[0]),float(y[1]))
 print('moment/derivative',n,d,float(y[0]),float(y[1]))
import sympy as sy
y=sy.symbols('y')
Z=y+14
R=(Z-168/Z)/2; S=(Z+168/Z)/2; V=R**2-1
P=sy.Poly(sy.cancel(8*Z**3*(9*V*(S+13*R)+429*S+1209*R+156*V-156*R*S-8580)),y)
assert [P.nth(i) for i in range(7)]==[-83900544,-18345600,10456992,3691968,316008,10584,126]
print('N15_GROUP_EXACT_PASS')
```
