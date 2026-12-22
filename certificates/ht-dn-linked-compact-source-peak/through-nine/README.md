# Bounded next bridge plus purely analytic improved late cutoff

Frozen candidate (not executed): certify J<0 for λ=[1,2], h=[2,3]
(p=[4,9]); no wider evaluation. One process after separate Go,
SHA256SUMS + fresh log, 20+1s / 512MiB:
 (ulimit -v 524288; TIMEFORMAT='elapsed=%R'; time timeout -k 1s 20s python3 -I check.py)
Unchanged midpoint/first derivative framework and source pins. Fixed
16x16 base, depth ≤8 and ≤8192 visits; first terminal nonpass stops.
True h-second-derivative bound improves by factor 1/4 since h≥2.
Degree 120 erfc Taylor suffices: the parity tail first terms are
  2*122*(121/2)^3*3^121/60!, 123*61^3*3^122/61!,
and adjacent same-parity envelope ratio
  ((n+3)/(n+1))*((n+2)/n)^3*18/(n+2)
decreases from n=121 and is <1/6. Sum ≤6/5 times first terms, <1e−12
per modal quantity for H,G,DG,D²G. 384-bit outward rounding of
exact coefficients is preserved, with coefficient uncertainty
from Machin π propagated. This candidate is not proposed up to h=13.

## Analytic late bound improved from p>=729 to p>=169

Write scalar g(y)=E[y T exp(-y T)], linked rho(X) the positive
Poisson sum, and G(p)=int_0^1 rho(X)g(pX)dX. Native densities vanish
at X=1 because of (1-X)^2; uniform derivative convergence by
the same Bernstein bound as in PROOF-original-endpoints.md makes
rho C¹ and rho(1)=0. The earlier exact low rows plus positive
degree envelope give
  L=||rho'||∞ < 16/5+17/5+52/75+8/45+1/30 < 151/20;
also rho(0)>=12/5. Here λ∈[1,2]. Since dg is smooth for y>0
and g(y)=O(sqrt y) as y→0, substituting y=pX and integrating by
parts yields
  p DG = - int_0^p g(y)[rho(y/p)+(y/p)rho'(y/p)]dy.
The upper boundary term is zero by rho(1)=0; lower is zero by
y*g(y)→0. By Tonelli int_0^∞ g(y)dy = E[1/T]=1. The beta-prime
density gives
  g(y) <= (2/pi)y ∫ t^(3/2) t^(-2) exp(-yt)dt
        = (1/sqrt(pi))*2 sqrt(y)  [the alternate small-y bound],
  g(y) <= (2/pi)y ∫ t^(3/2) exp(-yt)dt
        = 3/(2sqrt(pi)) y^(-3/2)  [large-y bound].
The indicated small-y bound suffices for the boundary term; the
large-y bound is pointwise valid for all y>0. Since
rho(y/p)+(y/p)rho'(y/p) >= rho(0)-2L y/p, positivity of g gives
  p DG <= -rho(0)
      + rho(0) ∫_p^∞g(y)dy + (2L/p)∫_0^p y*g(y)dy
      <= -(1-3/(sqrt(pi)*sqrt(p)))rho(0)
             + 6L/(sqrt(pi)*sqrt(p)).
At sqrt(p)>=13 use sqrt(pi)>7/4. Then p DG is bounded above by
  -(1-12/91)*(12/5) + (24/91)*(151/20)
  = -42/455 <0.
This is a genuine analytic tail bound for strict J<0, and no
numerical erfc/function evaluations enter it. Following a successful
candidate h=[2,3], the only uncovered h would be 3<h<13, but as
frozen no coverage of h>2 follows from the unrun candidate.

## Precision-only correction, not executed
The 384-bit scale leaves propagated fixed-point rounding at worst
along degree-120 Horner bounded by powers of 3/2^384. Indeed
3^120 < 2^192 (since 3^5<2^8), so amplification retains >192
bits against unit interval roundoff, before the small operation-count
factor. Derivative coefficient factors are exact before rounding.
Machin atan now uses terms k=0..64 (even final k), lower endpoint
the first discarded term -x^131/131, and the same directed pi and
sqrt transforms. Its pi uncertainty is <16/(131*5^131) +
4/(131*239^131); nothing here treats it as exact or assumes
the full 384-bit grid precision. The original signed straddle
log is preserved. Everything else, including domain, stopping
rules and analytically bounded series tails, is unchanged.
