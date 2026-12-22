# Exact right-edge order and positive leading coefficient of every native Gaussian mode

For every integer j>=0 the native residue polynomial has exactly the factorization
  rho_j(X)=(1-X)^(j+2) g_j(X),
  deg g_j <= j+1,
  g_j(1)=(48/5) (2j)!/[4^j j! (j+2)!] >0.
This is an all-order analytic valuation and coefficient, not an extrapolation from the finite exact regional replays. It implies positive density and strictly negative logarithmic curvature on a one-sided neighborhood of X=1 for each j. It does not give a uniform neighborhood, positivity/curvature on the whole support, or a higher-mode peak theorem.

## Native moment normalization

Let rho^[k] be the native covariance moment polynomial at moment index k, so rho_j=sum_(k=0)^(2j) binom(2j,k)(-2)^k rho^[k]. Its Mellin formula at nonnegative integer n is
  integral_0^1 X^n rho^[k](X)dX = (96/5) P(k,-n)/prod_(u=1)^(k+4)(n+u).
Here P is the exact native cropped factor polynomial; this follows by its partial fractions on the original k+4 poles. Work at n->+infinity, with each k fixed.

Use the original indices K=k+1-i, l, h, N=i-l-h, and put H0=h+N, m=K+H0. For these four counts K+l+h+N=k+1. The original row weight is their multinomial coefficient times 1/(k+2+l-i+h), where the denominator is the integral of T^(K+l+h) over T in [0,1]. Return the cropped factors to their original two even lists of lengths K,H0, the two odd-minus lists of lengths K+h,N, and the independent odd-plus list of length l. The exact removed product is prod_(r=2)^(m+1)(r+2n) at s=-n.

The surviving core list has m factors with leading scale 2n and the external l list has leading scale -2n. Together with the original factor 2^l/2^(2k+2), the row leading scale is 2^(-k-1) n^(k+1) times (-2)^l. After factoring those powers, one can sum normalized row products against the signed multinomial weights
  (T,-2T,T,1)
on (K,l,h,N), integrated over T from 0 to 1. The signed weights sum to one. The leading moment normalization, including the k+4 denominator factors n+u and the constant 96/5, is therefore (48/5) 2^(-k) n^(-3).

## Degree filtration in the inverse moment

For a fixed row the normalized factors are 1+c/n. In the four uncut shifted lists the offsets c are the original even/odd integer entries divided by 2; the external odd list uses their negatives. The divisor contains normalized removed factors with offsets r/2 and the Mellin denominator with offsets u. At inverse order a>=1 in the formal logarithm of the normalized product, the coefficient is a signed power sum of these offsets divided by a. It is a polynomial of total count-degree at most a+1: each list sum is over consecutive offsets and is polynomial in its integer length. Constants and the use of k+4 instead of k+1 do not affect the highest count-degree. Restoring the uncut lists and the common removed product is what makes this bound uniform across the conditional crop cases.

Exponentiating, the coefficient at n^(-r) has total degree <=2r. Its part of degree 2r comes solely from the r-fold product of the quadratic leading part of the first inverse-order logarithm, divided by r!. Indeed any logarithm term of order a>1 has degree a+1<2a. The signed multinomial sum preserves the degree bound in k: each product of falling factorial count powers of total degree q sums exactly to (k+1)_q times the corresponding powers of the signed weights, since their sum is one. This identity is polynomial and does not require nonnegative weights. For the leading homogeneous part, its coefficient of k^q is obtained by evaluating at the four proportions (T,-2T,T,1). Integration over T preserves degree.

Put t=T. The resulting quadratic leading coefficient of the first logarithm per (k+1)^2 is
  [t^2+(1+t)^2+(2t)^2+1-(-2t)^2]/2 - (1+2t)^2/4 - 1/2 = 1/4.
The five terms inside the first bracket come from the four original lists and the negative external list. The separate subtractions are the common removed factor offsets and the Mellin denominator. Thus
  integral X^n rho^[k](X)dX =
    (48/5) 2^(-k) n^(-3) sum_(r>=0) q_r(k) n^(-r),
where each q_r(k) is a polynomial of degree at most 2r and its coefficient of k^(2r) is 1/(4^r r!). This is an expansion at n=infinity of fixed rational functions; only finitely many terms are needed for each mode.

## Exact valuation

In the mode sum the factor (-2)^k cancels 2^(-k), leaving the signed finite difference of order 2j in k. All inverse powers r<j vanish by the degree bound. At r=j the finite difference is exactly (2j)!/(4^j j!), as 2j is even and the highest-degree coefficient has just been found. Thus
  integral_0^1 X^n rho_j(X)dX =
    (48/5) (2j)!/(4^j j!) * n^(-j-3) + O(n^(-j-4)).
Each rho^[k] is a polynomial of degree <=k+3 from its poles, so rho_j has degree <=2j+3. For a nonzero polynomial with exact vanishing order a at X=1 and leading coefficient c in powers of 1-X, its moment starts with c*a!*n^(-a-1), by the ordinary Beta integral and the finite Taylor expansion. Comparison proves a=j+2 and the claimed coefficient, and gives deg g_j<=j+1.

Since g_j(1)>0, g_j is strictly positive near 1 for each fixed j. There, log(X rho_j(X)) has strict negative second derivative in log X sufficiently close to 1: the contribution from (1-X)^(j+2) is -(j+2)X/(1-X)^2 and the logarithmic derivatives of g_j stay bounded. No uniform-in-j neighborhood or scaled cutoff has been certified. In particular this exact edge theorem does not bypass any middle or near-zero regional curvature proof.

Independent symbolic cross-check: the first-log homogeneous quadratic in the original counts agrees before substitution and evaluates to 1/4 under the signed multinomial proportions. This calculation is independent of any finite mode replay.
