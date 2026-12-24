# Positive local equal-ratio height for the actual fully uncut named DD label

This certifies d_E(0)−2d_J(0)>0. It is the density at equal absolute old-terminal ratio, not its total integral O(0). All conductance and real Gaussian integrations are uncut. The result signs every sufficiently localized physically nonnegative old/exterior marker that induces a nonzero nonnegative ratio test supported close enough to |x1/x0|=1, in the fixed common orientation. It does not imply a sign for the original tent profiles or constant old-terminal profile.

## Active lower

Use F(a)=E[(1+a p/Z)^(-1/2)], G(a)=F(a)−aF'(a) with independent p~Gamma(4,1), Z~Gamma(1,1). In the prior formula for d_E(0) put a=h/(1+h):
  d_E(0)=(5/(6π))∫₀¹ (1−2a)√[(1−a)/a] F(a) da.
Since F decreases, the signed product is everywhere at least the same weight times F(1/2). The weight integral is π/4 by the Beta(1/2,3/2) first moment. Convexity of F and its tangent at one give F(1/2)≥(13/11)F(1), since −F'(1)=(4/11)F(1) by the Beta(4,1) law of p/(p+Z). That same Beta law gives F(1)=4 B(4,3/2)=128/315. Thus
  d_E(0)/2 ≥ 104/2079.

## Mixed direct upper by an exact Beta integral

Write l=1−t, a=r/(1+t²r), k=l²+1/r. The mixed height formula established earlier is
  d_J(0)=(2/π)∫ K_t(r) r^(-1/2)[F(a)−2lG(a) − F(ka)/k + 2l G(ka)/k²] drdt.
Since F≤G≤(3/2)F and 0≤F≤1 (use −aF'∈[0,F/2]), the direct bracket is bounded above by (2t−1)_+, and the reciprocal bracket by k^(-1)(3l/k−1)_+. The exact kernel is
  K_t(r)=(5/(12π)) r/(1+t²r)^4 ∫_(tl)^(1/r) t Φ(t+t l²/w)(1−wr)^(3/2)/(w+l²)^(3/2) dw.
Swap the two positive upper integrations. For fixed (t,w) the exact elementary Beta integral is
  ∫₀^(1/w) r^(1/2)(1−wr)^(3/2)/(1+t²r)^4 dr = π/[16(w+t²)^(3/2)].
Indeed x=(w+t²)r/(1+t²r) gives Beta(3/2,5/2) after cancellation of the powers of 1+t²r. Now use Φ≤π/2 and the exact w integral
  ∫_(tl)^∞ [(w+l²)(w+t²)]^(−3/2) dw=2/[√(tl)(1+2√(tl))].
This follows by differentiating (2w+l²+t²)/√[(w+l²)(w+t²)] and extends at t=1/2 by continuity. The direct upper is at most
  (5/96)∫_(1/2)^1 (2t−1)t/[√(tl)(1+2√(tl))]dt ≤ 5 log 2/96,
by t≤1 and u=2√(tl).

## Reciprocal upper by a 1024-box exact integer certificate

Apply the same Beta change x=(w+t²)r/(1+t²r). If z=1/k then z=x/[w+t²−(t²−l²)x] ≤ x/[t(1−x)+l x], since w≥tl. The nonnegative z(3lz−1)_+ increases in z, so substituting this upper value gives
  Q(t,x)=x[(t+2l)x−t]_+/[t(1−x)+l x]^2.
After the same Φ cap and explicit w integral, the reciprocal upper is (5/96)I with
  I=∫₀¹ [√(t/l)/(1+2√(tl))] E_{X~Beta(3/2,5/2)} Q(t,X) dt.
There is no singular-corner quadrature needed. Set y=√t/(√t+√l), a=y²(1−x), b=(1−y)² x, p=a/(a+b). The entire transformed positive integrand is exactly
  I = (32/π)∫₀¹∫₀¹ x^(3/2)√(1−x) · p(2−3p)_+ dxdy.
At the two undefined corner ratios use any value in [0,1]; they have zero measure and all boxes are bounded with the universal maximum 1/3.

For reproducibility use 32×32 uniform rational boxes, n=32, with y-index i and x-index j starting from zero. Common numerator bounds for a,b with denominator n³ are a_lo=i²(n−j−1), a_hi=(i+1)²(n−j), b_lo=(n−i−1)²j, b_hi=(n−i)²(j+1). The ratio bounds are a_lo/(a_lo+b_hi) and a_hi/(a_hi+b_lo), with endpoint defaults if needed. The upper of p(2−3p)_+ is at p=1/3 clipped to that interval, or zero if entirely above 2/3. For the radical use √[(j+1)^3(n−j)/n⁴]. Bound it above in units 10^−8 by upward-rounded integer square root. Multiply by the exact rational parabola maximum and round each product upward in the same units. The product sum in those units is exactly 2,492,093,102, by the standalone integer replay DD_UNCUT_LOCAL_HEIGHT_RECIPROCAL_EXACT_CERTIFICATE.js. The universal elementary π>25/8 gives
  I≤(256/25)·2492093102/(10^8·32²)=0.2492093102<1/4.
No floating-point estimate is used in this certification. The inequality π>25/8 follows, e.g., from Machin plus lower arctan(1/5)>1/5−1/375 and upper arctan(1/239)<1/239. Strict log 2<347/500 follows from its atanh(1/3) series through the first three terms with the geometric remainder.

## Strict gap

Therefore d_J(0)<(5/96)(347/500+1/4)=59/1200, while d_E(0)/2≥104/2079. Thus
  d_E(0)−2d_J(0) > 2(104/2079−59/1200) > 17/10000.
By the proved continuity of the actual unfolded log-ratio density g at u=0, g(0)=[d_E(0)−2d_J(0)]/4 is strictly positive. Thus any nonzero nonnegative local log-ratio test supported sufficiently close to zero gives a strictly positive physical response. A concrete family is one smooth nonnegative even old-marker annulus and one smooth nonnegative effective exterior annulus, both centered at the same allowed radius and with sufficient log-narrowness; their induced ratio test is nonnegative and supported near zero. The exterior weight is realized by nonnegative f0,g with the common baseline construction. This uses no signed exterior contrast, and leaves the original Gaussian-only or natural-tent sign and the constant-marker integral O(0) unresolved.
