# Closed ζ(2) residue and exact vanishing classification for the cross-arm family

For the oriented cross-arm family with h hub pairs and p tip pairs (loop rank L=4+2h+2p), use S_(h,p) defined in the arbitrary-pair recurrence. Its normalized ζ(2) channel is determined by the rational residue R₀ at x=2N+1=0: the coefficient of π² in S is −R₀/8, equivalently that of ζ(2) is −3R₀/4. The exact closed expression is
     
    a = h+1/2,
    R₀ = |binom(1/2,p+1)| (2h+3)(2h+5)(2p+1) a B(a,p+2)
             · [h − 2p + 2 − hp(h+3)]
               / [4(a+p+2)(a+p+3)] ,
     
where B is the Euler beta function (rational at these arguments). All factors outside the square bracket are strictly positive. Consequently:
     
    p=0, any h≥0: R₀>0, and the normalized ζ(2) coefficient is negative;
    (h,p)=(0,1): R₀=0, and the normalized period is purely rational;
    p≥1 otherwise: R₀<0, and the normalized ζ(2) coefficient is positive.
     
This classifies the ζ(2) channel for the entire two-parameter family, not just the first eight loops. It does not assert that the rational coefficient is nonzero in all sectors; for instance the established h=0,p=2 period has no rational part. The sign in this table is the coefficient in S after the fixed phase and π powers are stripped, not the raw oriented phase of the graph.

## Derivation: boundary residue as beta finite difference

In the arbitrary-pair rational master expansion, for a term with angular index j, branch e∈{0,1}, and binomial shift ell∈[0,j], the s-integral denominators have shifts x+2(j−ell),...,x+2(p+2−ell). Thus only ell=j can contribute the pole at x=0. In that term all the remaining denominator factors at x=0 multiply to 2^(p−j+2)(p−j+2)!, exactly canceling the beta-integral numerator. The Schwinger series binomial becomes binom(1/2−e,p+1). Therefore
     
    R₀= Σ_(j=0)^p (−1)^j [
             binom(1/2,p+1) D_(0,j)
             + binom(−1/2,p+1) D_(1,j) ] .
     
It is essential here that binom(−1/2,p+1)=−(2p+1) binom(1/2,p+1), not its reciprocal. Write r=p−j and c=(2h+3)(2h+5). Applying half-integer gamma factorials to the already established D-coefficients gives
     
    D_(0,j) = c(2p+1)(2h+1) binom(p,j)
               (2r+1)/[(2h+2r+1)(2h+2r+3)(2h+2r+5)],
    D_(1,j) = c(2p+1) binom(p,j)
               (2r+3)/[(2h+2r+3)(2h+2r+5)(2h+2r+7)] .
     
For example the factorial products in the first branch simplify to (2r+1) binom(p,j) before including the angular ratios and the factors (2p+1)(2h+1). The second branch gives (2r+3) binom(p,j)/4, with the extra 4 canceled by its angular ratio.

For a=h+1/2 the first rational kernel above, without the exterior constants and binomial, is
     
    (2r+1)/[8(a+r)_3] =
       [1/((a+r+1)(a+r+2)) − h/(a+r)_3]/4.
     
The second is the same expression with a replaced by a+1 in denominators (h kept fixed). Represent the two reciprocal products by beta integrals. Then Σ_j(−1)^j binom(p,j)t^(p−j) = (−1)^p(1−t)^p, and the two summed kernels become
     
    (−1)^p/4 [B(a+1,p+2) − (h/2) B(a,p+3)],
    (−1)^p/4 [B(a+2,p+2) − (h/2) B(a+1,p+3)].
     
The first bracket is B(a,p+2)(1−hp)/[2(a+p+2)]. The second is B(a+1,p+2)(3−hp)/[2(a+p+3)]. Substitute the constants (2h+1) and −(2p+1) from the residue comparison. The combined polynomial is
     
    (2h+2p+7)(1−hp) − (2p+1)(3−hp)
       = 2[h−2p+2−hp(h+3)] .
     
The sign (−1)^p cancels the sign of binom(1/2,p+1), yielding the closed expression. For p≥1, the bracket is strictly decreasing in p; at p=1 it equals −h(h+2), so it is negative for h≥1 and zero only at h=0,p=1. At h=0 it is exactly 2−2p. For p=0 it is h+2 positive. This completes the exact classification. No implication for weighted diagram sums, unrelated topologies, entry 10, or odd zeta irrationality is intended.