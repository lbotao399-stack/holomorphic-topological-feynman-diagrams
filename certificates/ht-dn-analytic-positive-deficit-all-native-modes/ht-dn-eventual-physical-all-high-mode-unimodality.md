# Eventual physical Gaussian pin unimodality at all sufficiently large mode orders

For the original native Gaussian Poisson mode indexed by j, there exists j0 such that every integer j>=j0 has a full physical smoothed elasticity with one ordinary maximum and strictly opposite slopes on either side. The theorem does not identify j0 and does not fill the finite range above the established individual computations. It does not assert that positive mixtures of modes are unimodal.

The new ingredient is a cancellation-safe positive Laplace representation of the normalized native profile g_j and a global curvature correction bound uniform in j and in both endpoints. Combined with the separately established complex-compact left scaling, this fills all moving-coordinate gaps for sufficiently large j.

## 1. Exact rational phase and Laplace representation

Recall rho_j(X)=(1-X)^(j+2)g_j(X), N=2j+3, C_j=(48/5)(2j)!/(2j+3)!, and the exact positive coefficient form
  rho_j(X)=C_j[q^j]{
     (N X/2)(s^-5+s^-4) B_X^(N-1)
     +(s^-5/2+s^-4) B_X^N },
  s=sqrt(1-q), B_X=1-X(1+s)/2.
Fix any 0<X<1 and put kappa=X/(2-X), so 0<kappa<1. In the Cauchy coefficient contour around q=0, first use q=1-s^2 with s near 1, and then
  s=(kappa+v)/(1+kappa v).
The contour maps to a positive contour about v=1; both changes are locally holomorphic with nonzero derivative. The exact identities are
  q=(1-kappa^2)(1-v^2)/(1+kappa v)^2,
  dq/q=-2(kappa+v)dv/[(1+kappa v)(1-v^2)],
  B_X=(1-kappa)/(1+kappa v),
  B_X^2/q=(1-X)/(1-v^2).
Using these in the coefficient integral and dividing by (1-X)^(j+2) gives
  g_j(X)=C_j(1+kappa)^2 Res_(v=1)
        [-J(v)/((kappa+v)^4(1-v^2)^(j+1))],
  J(v)=2N kappa(1+kappa v)(1+v)+(1-kappa)[1+2kappa+(2+kappa)v].
For example the first integrand term has (1+s)=(1+kappa)(1+v)/(1+kappa v), which cancels the prefactor N X to N X(1+kappa)=2N kappa. The other term is the linear factor from 1/2+s. Both retain the single dq/q minus sign.

The only poles of this rational integrand are at 1,-1,-kappa. Close its imaginary-axis contour to the right, along the imaginary axis from top to bottom. The semicircle tends to zero since the integrand is O(|v|^(-2j-4)). With v=i t, the downward orientation cancels the explicit numerator minus sign, giving
  g_j(X)=C_j(1+kappa)^2 (1/(2 pi)) int_R
          J(i t)/[(kappa+i t)^4(1+t^2)^(j+1)] dt.
Expand J by powers of v+kappa:
  a0=(1-kappa)(1-kappa^2)(2N kappa+1),
  a1=(1-kappa)[2N kappa(1+2kappa)+kappa+2],
  a2=2N kappa^2.
Every coefficient is strictly positive for 0<kappa<1. For m=2,3,4 define
  K_j(u)=(1/(2 pi)) int_R exp(-i t u)(1+t^2)^(-j-1) dt,
  L_m(kappa)=int_0^infty u^(m-1) exp(-kappa u) K_j(u) du / Gamma(m).
The Laplace representation of (kappa+i t)^(-m) and absolute integrability justify Fubini. Thus exactly
  g_j(X)= C_j(1+kappa)^2 [a0 L_4(kappa)+a1 L_3(kappa)+a2 L_2(kappa)].

## 2. Uniform log-curvature bound from monotone tilt

The Fourier kernel is a strictly positive Gaussian scale mixture:
  K_j(u)=1/[2 sqrt(pi) Gamma(j+1)] int_0^infty
          a^(j-1/2) exp(-a-u^2/(4a)) da.
This follows by Gamma mixing of (1+t^2)^(-j-1) and the ordinary Fourier transform of a Gaussian; both integrals are absolutely justified for j>=0. Every scale integrand decreases strictly for u>0, so K_j is positive and decreasing on [0,infty).

For each m,kappa let E_m be the normalized probability expectation with density proportional to u^(m-1) exp(-kappa u) K_j(u). Relative to the Gamma(m, rate=kappa) law its likelihood tilt K_j is decreasing. For every increasing integrable f, E_Gamma[f K_j] <= E_Gamma[f] E_Gamma[K_j], by the sign of covariance of oppositely monotone functions (or the two-copy covariance identity). Therefore
  kappa E_m[u] <= m,    kappa^2 E_m[u^2] <= m(m+1).
All moments here are finite. Differentiating in v0=log kappa under the integral gives
  d_v0 log L_m = -kappa E_m[u],
  d_v0^2 log L_m = -kappa E_m[u] + kappa^2 Var_m(u).
Thus the first absolute value is at most 4 and the second derivative has upper bound 20 for all included m, uniformly over j,kappa.

For each a_i the absolute logarithmic slope in v0 is <=3/(1-kappa), and the logarithmic second derivative has upper bound 1. Indeed the log slopes of 1-kappa and 1-kappa^2 have absolute value at most 1/(1-kappa) each, and both logarithms have negative second derivative. Every positive-coefficient polynomial in kappa of degree <=2 has log slope between 0 and 2 and log curvature at most 1 in v0: its first slope is the mean of the exponents under their positive normalized tilted weights, its second slope their variance <=1. For a0 this positive polynomial has degree one (slope <=1); for a1 it has degree two; for a2 the log slope is exactly 2 and curvature zero. This proves the stated uniform bounds without any coefficient-size assumption on N.

Each summand a_i L_(4-i) consequently has log slope of magnitude at most 7/(1-kappa) and log curvature at most 21. For their positive sum, the first log derivative is the mixture mean of the slopes and the second is the mixture mean of the curvatures plus the variance of slopes. The latter variance is at most 49/(1-kappa)^2 since slopes lie in the symmetric interval with that half-width. Including the prefactor (1+kappa)^2 now gives
  |d_v0 log g_j| <= 8/(1-kappa),    d_v0^2 log g_j <= 71/(1-kappa)^2.
All statements remain valid arbitrarily near either endpoint of 0<kappa<1.

Put u0=log X. Directly d_u0 v0=1+kappa<=2 and d_u0^2 v0=kappa(1+kappa)<=2. Since 1-kappa=2(1-X)/(2-X)>=1-X, the chain rule and the two previous estimates yield
  d_u0^2 log g_j(X) <= 300/(1-X)^2.
Thus the exact count-dependent edge factor provides the uniform physical bound
  d_(log X)^2 log[X rho_j(X)]
     <= [300-(j+2)X]/(1-X)^2,
strictly negative whenever X>=301/j (and X<1). This does not need either version of Bernstein log-concavity.

## 3. Complete regional hypotheses for sufficiently large j

Use the established scaled-left profile
  P_j(z)=rho_j(z/j)/rho_j(0) -> exp(-z)(1+2z)
uniformly on every fixed complex z disk, with fixed derivatives converging on smaller disks by Cauchy. Since m(X)=X rho_j(X),
  d_X m(X)/rho_j(0) = P_j(z)+zP'_j(z)
      -> exp(-z)(1+3z-2z^2)
for z=jX. This is strictly positive throughout real z in [0,1]. On [1,301], the limiting logarithmic-coordinate curvature of m is
  z[-1+2/(1+2z)^2],
strictly negative, and uniform convergence follows by using log P_j on a small neighborhood of the positive real compact. Thus for all sufficiently large j, the single cutoff X0=1/j has:
- m'(X)>0 throughout 0<X<=X0;
- strict negative d_(log X)^2 log m throughout X0<=X<1.
The latter combines compact scaled z in [1,301] with the exact uniform bound for X>=301/j. Native positivity throughout the support is known directly, also visible in the representation above. The true deficit delta_j>0 for all nonzero j was proved separately by the exact beta expectation. No explicit threshold j0 is extracted from this eventual profile argument.

## 4. Transfer to one ordinary maximum of the actual Gaussian-smoothed ratio

Set y=-log X and now denote m(y)=X rho_j(X) (zero for y<0), F(y)=int_0^y m(s)ds on y>=0 (zero below). Let Q=m/(delta_j+F) and h=(log m)' in the y coordinate. The two regional properties give h'<0 on 0<y<=log j and h<0 on y>=log j. Near y=0, m vanishes at the exact order j+2, so h initially diverges positively. At y=infinity m tends to zero. The integrating-factor identity
  Q'=Q(h-Q),    (h-Q)' + Q(h-Q)=h'
shows that h-Q crosses zero exactly once, from positive to negative, in the first region, then stays negative. Thus Q is a strict one-peak input and each level below its maximum gives the negative-positive-negative sign pattern for m-q(delta_j+F).

The actual Gaussian scalar pin derivative in log p is the same strictly confluent TP3 kernel previously proved from a log-Gamma convolution. The [finite-mode physical transfer proof](../ht-boundary-dn-modes-twenty-seven-thirty/PHYSICAL_UNIMODALITY.md#transfer-to-the-actual-gaussian-smoothing) identifies its numerator and denominator as K*m and K*(delta_j+F); they are not approximated in this argument. For a positive level q below the input maximum, the sign-switch determinant at the two input switch points forbids any three zeros of the smoothed numerator-minus-q-denominator, counting multiplicity, by strict confluent TP3. At or above the input maximum its convolution is strictly negative. The actual smoothed ratio is positive and tends to zero at both ends (dominated scalar endpoint limits and delta_j>0). Therefore every level below its maximum has exactly two simple crossings, the maximum is unique, and a degenerate maximum would give a forbidden triple zero. Its slopes are strict on either side. This is exactly the prior physical TP3 transfer, now with all actual regional hypotheses proved for sufficiently large j.

The theorem is cofinite, not an all-j completion: the finite interval between previously individually certified modes and the unspecified threshold remains unaddressed. It is for each individual physical Gaussian mode and imposes no sign, uniqueness, or positivity conditions on arbitrary new mixtures.

The phase transformation, Jacobian, residues' common rational amplitude for j=0 through 3, and the positive coefficient decomposition were separately checked by exact symbolic identities. The eventual bound uses the exact formula, not low-mode data.
