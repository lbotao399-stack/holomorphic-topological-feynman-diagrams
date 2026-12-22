# Opposite N15 antipodal retuned split directions

## Negative-slope split and rank three

Start at the grouped N15 tune of [the two-group obstruction](FIFTEEN_TERMINAL_ANTIPODAL_TWO_GROUP_NO_GO.md): exposed +i direct, −i subdivided, inactive one path slope +13x and all others −x, x_* in I=[33898,33900]/100000, where K₁=K₃=0 and K₅<0. Here K_n is the radial moment coefficient normalized by the positive E[v^(n/2)] as in the preceding notes. We derive a genuinely independent third direction through a pair splitting, and then realize rank three at nearby distinct physical pins.

### Exact curvature operator

Select two of the negative subdivided paths and change their slopes to −x+t and −x−t. The balance identity E[V]=0 is preserved. Since the two paths have equal shape 1/2, exchanging them negates t without changing any K_n. The moments are analytic in s=t² near zero (real restrictions s≥0 can be extended by their convergent even Taylor series).

Let Z∼Beta(1/2,13/2) be the positive path share and u=√(1+x²), w=√(1+169x²), U₀=u+(w−u)Z, V₀=x(14Z−1). For the two selected negative path shares write their difference δ and sum ζ. Conditional on Z, the remaining shape is 13/2 and their two parameters are 1/2 each, so E[δ|Z]=0, E[δ²|Z]=4(1−Z)²/195, E[ζ|Z]=2(1−Z)/13. At fixed angular shares the expansions are
U=U₀−(x/u)δt+ζt²/(2u³)+O(t³), V=V₀+δt .
For any polynomial F(U,V), averaging its second Taylor coefficient therefore computes its s derivative exactly:
E_Z[(1−Z)/(13u³) F_U(U₀,V₀)
 + (2/195)(1−Z)²{(−x/u)² F_UU+2(−x/u)F_UV+F_VV}(U₀,V₀)].
This combines the actual variance and the change of real inverse slope (not just a formal split of V). It also respects κ₁=0 identically.

## Exact determinant receipt

Apply the curvature operator separately to every monomial U^rV^s in the exact signed K₃,K₅ coefficient sums of [the exact moment criterion](ODD_ANTIPODAL_LEADING_LOG_MOMENT_CRITERION.md). For reproducibility, a mixed moment with an extra (1−Z)^q is evaluated by the same two-binomial formula M_{r,s} as in the preceding N15 note, replacing (1/2)_(i+j)/(7)_(i+j) by (1/2)_(i+j)(13/2)_q/(7)_(i+j+q). Use q=1 for F_U and q=2 for the Hessian. The x derivatives use the exact grouped dual interval recipe. Then the 96-bit rational differential interval evaluation on I gives the following strict rational bounds:
K₃_x∈(−1321/1000,−1318/1000),
K₃_s∈(4976/100000,4978/100000),
K₅_x∈(−1896/100,−1888/100),
K₅_s∈(1884/10000,1888/10000).
Each comparison was checked with exact BigInt fractions. They imply
Δ = K₃_x K₅_s−K₃_s K₅_x ∈ (2/3,3/4).
Consequently, along K₃=0 and at fixed other parameters, the s derivative of K₅ is Δ/K₃_x<0. This split direction is independent, but its local sign moves K₅ farther from zero rather than toward the desired leading-log tuning.

### Distinct physical configurations and rank three

An independent y shift on the positive path slope changes K₁=−y/14 exactly. For the other eight negative subdivided paths choose offsets jη, j=±1,…,±4, and retain one direct inactive pin at slope −x. The first two split paths remain −x±t. At y=0 all those changes preserve K₁=0. The angular moments continue analytically in (x,s,η) (the exchange of the selected pair preserves evenness for all fixed η). IFT at (x_*,0,0) gives an x(s,η) with K₃=0; K₅ remains negative by continuity. Take η=t² and t>0 sufficiently small. Then all twelve inactive pins are distinct: the eight η offsets are smaller than t, and the positive path and inactive direct pin are distinct from the two shifted groups. For evaluating a Jacobian, vary x,t,y at fixed η of this chosen configuration. The determinant in those three directions is nonzero because K₁_y=−1/14, K₁_x=K₁_t=0, and the (x,t) determinant of K₃,K₅ equals 2t times the continuous nonzero (x,s) determinant. Thus the full physical moment map (κ₁,κ₃,κ₅) has rank three at nearby actual double-tuned configurations. The first three potential physical pole coefficients inherit the same rank by their triangular dependence on the moment jets with nonzero diagonal.

This establishes a concrete independent third slope direction and a local sign obstruction to reaching κ₅=0 along it, not existence of a triple-root or of a leading N15 logarithm in this geometry. Physical prefactors are nonzero at the spectral point as before; this is a statement about local leading-pole unfolding, not a differential-rank theorem.

## Positive-slope split with opposite retuned sign

Use the N15 boundary-origin antipodal geometry (+i direct, −i subdivided) and the same exact K_n normalized angular moments as in the preceding negative-slope calculation. This time group three inactive subdivided paths at positive slope (11/3)x (total shape 3/2), and the remaining inactive direct pin and eight inactive subdivided paths at negative slope −x (total shape 11/2). The weighted slope sum is zero, hence K₁=0 exactly. We prove a local physical direction on the tune K₃=0 that strictly increases K₅, in contrast to the earlier negative-slope pair split. No crossing of K₅=0 is claimed.

Let Z∼Beta(3/2,11/2) be the positive-group share, u=√(1+x²), w=√(1+(11x/3)²), U₀=u+(w−u)Z and V₀=x((14/3)Z−1). In the same finite mixed moment formula as the former grouped path substitute
E[U₀^r V₀^m (Z)^q] =
x^m Σ_{i≤r,j≤m} binom(r,i)binom(m,j)u^(r−i)(w−u)^i(−1)^(m−j)(14/3)^j (3/2)_(i+j+q)/(7)_(i+j+q).
The normalized K_n coefficient rule is unchanged because the total shape is still seven. On bracket I=[13384465,13384468]/10^7, exact rational interval computation gives K₃(left)∈(8,11)·10^−8, K₃(right)∈(−11,−8)·10^−8, K₅(I)⊂(−9,−8), and K₃_x(I)⊂(−662/1000,−660/1000). Thus a unique simple grouped K₃ zero lies within this bracket.

Select two of the three positive path slopes and shift them by ±t, preserving their balance. Set s=t²; moments are analytic in s since exchanging the equal paths flips t. Conditional on Z, their share difference δ has mean zero and E[δ²|Z]=4Z²/15; their sum ζ has E[ζ|Z]=2Z/3. Expanding the positive-group inverse real slope, U=U₀+ (11x/(3w))δt+ζt²/(2w³)+O(t³), V=V₀+δt. The curvature coefficient for a polynomial F(U,V) is therefore exactly
E_Z[ Z/(3w³) F_U + (2/15)Z² ((11x/(3w))² F_UU + 2(11x/(3w))F_UV+F_VV)]
at (U₀,V₀). This uses the full curvature of both moments, including that of U.

For exact replay, take the two-binomial mixed moment formula above with q=0 for x differentiation, q=1 for F_U and q=2 for the Hessian. Use the exact 96-bit sqrt interval prescription, derivative pairs, and normalized K_n coefficient sum from the earlier N11/N15 certificates. Direct BigInt interval comparison gives on I:
K₃_s∈(−623/10000,−622/10000),
K₅_x∈(−3761/100,−3759/100),
K₅_s∈(−217/100,−216/100),
Δ=K₃_x K₅_s−K₃_s K₅_x∈(−92/100,−90/100).
Therefore at the grouped tune the derivative of K₅ along K₃=0 in the balanced positive-pair split is Δ/K₃_x>0. The negative conditional K₅_s alone would predict the wrong sign: the compensating re-tuning in x is essential.

To realize this in distinct physical pins, split the eight negative path slopes by jη, j=±1,…,±4, keeping the negative direct slope at the center. Keep the third positive path centered and the other two at ±t offsets. These symmetric split variations maintain K₁=0 and preserve analytic evenness in t with η fixed. By IFT choose x(s,η) retuning K₃=0 near the grouped root, and for small t>0 choose η=t². All inactive pins then are distinct with positive real parts; the local derivative with respect to s at fixed small η retains its positive sign by continuity. The physical prefactors are nonzero as usual. This is a genuine opposite direction along the same two-moment tune for a different antipodal N15 family. It does not establish a triple-tuned zero or a leading-log example; the nearby K₅ stays negative and the simple physical pole persists.

## Standalone directed interval replay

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
def rise(a,n):
 v=F(1)
 for j in range(n):v*=a+j
 return v
def nb(a,n):
 v=F(1)
 for j in range(n):v*=F(a-j,j+1)
 return v
def run(l,h,d,c,ap,negpair):
 an=7-ap
 X=((F(l,d),F(h,d)),(F(1),F(1)))
 U=sqr(a(C(1),pow(X,2)))
 W=sqr(a(C(1),m(C(c*c),pow(X,2))))
 J=a(W,m(C(-1),U))
 def MOM(r,s,q=0):
  v=C(0)
  for i in range(r+1):
   for j in range(s+1):
    k=i+j
    bb=rise(ap,k)*rise(an,q)/rise(F(7),k+q) if negpair else rise(ap,k+q)/rise(F(7),k+q)
    z=comb(r,i)*comb(s,j)*(-1)**(s-j)*(c+1)**j*bb
    v=a(v,m(C(z),m(pow(U,r-i),pow(J,i))))
  return m(v,pow(X,s))
 coord=U if negpair else W
 iv=rec(coord[0])
 a1=M((F(1,13),F(1,13)) if negpair else (F(1,3),F(1,3)),M(iv,M(iv,iv)))
 sl=M((F(-1),F(-1)) if negpair else (c,c),M(X[0],iv))
 a2=(F(2,195),F(2,195)) if negpair else (F(2,15),F(2,15))
 def part(r,t):
  out=(F(0),F(0))
  def addpart(coef,rr,tt,q,fac):
   nonlocal out
   if fac:
    val=M((F(fac),F(fac)),M(coef,MOM(rr,tt,q)[0]))
    out=A(out,val)
  addpart(a1,r-1,t,1,r)
  addpart(M(a2,M(sl,sl)),r-2,t,2,r*(r-1))
  addpart(M(a2,sl),r-1,t-1,2,2*r*t)
  addpart(a2,r,t-2,2,t*(t-1))
  return out
 def K(n):
  v=C(0); ds=(F(0),F(0))
  for h in range(n+1):
   for aa in range(h//2+1):
    x=h//2
    c0=rise(F(1,2),x)/rise(F(1),x)*(-1)**(n-2*aa)*nb(-h,n-h)*comb(h,2*aa)*rise(F(1,2),aa)/rise(F(7+n-2*aa,2),aa)
    r,t=n-h,h-2*aa
    v=a(v,m(C(c0),MOM(r,t)))
    ds=A(ds,M((c0,c0),part(r,t)))
  return v,ds
 V3,S3=K(3); V5,S5=K(5)
 return V3,V5,S3,S5,A(M(V3[1],S5),N(M(S3,V5[1])))
e=run(33898,33900,100000,F(13),F(1,2),True)
f=run(13384465,13384468,10**7,F(11,3),F(3,2),False)
for v in (e,f): print([tuple(map(float,z)) for z in (v[0][1],v[1][1],v[2],v[3],v[4])])
for L,B in [(e,(F(2,3),F(3,4))),(f,(F(-92,100),F(-90,100)))]:
 assert B[0]<L[4][0]<=L[4][1]<B[1] and L[0][1][1]<0
for x, pair in [(13384465,(8,11)),(13384468,(-11,-8))]:
 v=run(x,x,10**7,F(11,3),F(3,2),False)[0][0]
 assert F(pair[0],10**8)<v[0]<=v[1]<F(pair[1],10**8)
assert F(-9)<f[1][0][0]<=f[1][0][1]<F(-8)
print('PASS exact opposite N15 retuned split directions')
```
