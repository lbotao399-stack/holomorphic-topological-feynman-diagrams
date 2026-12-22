# A sharper uniform curvature bound from log-concavity of the Laplace kernel

In the exact positive profile representation
  g_j(X)=C_j(1+kappa)^2 (a0 L_4+a1 L_3+a2 L_2),
  kappa=X/(2-X),
from the eventual physical unimodality proof, the logarithmic second derivative has the stronger bound
  (1-X)^2 d_(log X)^2 log g_j(X) <= 21/2
for every j>=0 and every 0<X<1. Consequently the physical native logarithmic curvature is strictly negative on X>=12/j (indeed X>=11/j) whenever that region is nonempty. This improves the compact left-scaling break point in the eventual unimodality theorem but does not extract its finite threshold.

## Log-concavity of the Fourier kernel and its Laplace tilt

The original K_j is the inverse Fourier transform of (1+t^2)^(-j-1). Besides the positive Gaussian scale mixture, it is exactly the convolution of j+1 centered Laplace densities u -> exp(-|u|)/2, whose Fourier transform is (1+t^2)^(-1). Each Laplace translation kernel is TP2 because its logarithm is concave (the two-by-two inequality is the monotonicity of increments of a concave function). TP2 is preserved by convolution: continuous Cauchy-Binet at order two integrates the product of the two nonnegative ordered two-by-two determinants. All translation integrals converge for these densities. The resulting TP2 inequality at symmetric row/column spacings implies midpoint log-concavity of K_j, hence log-concavity by continuity. This gives log-concavity without assuming any of the failed degree-d Bernstein minor conditions.

On u>0, K_j is smooth by the Gaussian scale mixture, and positive decreasing; at j=0 the familiar cusp at u=0 does not matter. Therefore h(u)=-u (log K_j)'(u) is nonnegative increasing on (0,infty), since the nonnegative factor -(log K_j)' is increasing. For the positive tilted expectation E_m in the previous proof integrate by parts to get
  kappa E_m[u] = m-E_m[h].
The lower-end boundary term vanishes because u^m K_j(u) tends to zero and K_j stays bounded; the other boundary vanishes by exp(-kappa u) and bounded K_j. The h and uh expectations are finite by the same integration-by-parts identity with exponents m and m+1 (using monotone K_j). Thus, writing v=log kappa,
  d_v log L_m=-kappa E_m[u]=-m+E_m[h] in [-m,0],
  d_v^2 log L_m=-kappa Cov_m(h,u) <=0.
The covariance is nonnegative by the two-copy formula for increasing functions. The derivatives under the normalized Laplace tilted expectation are justified by the stated integrability, uniformly locally for kappa>0. All inequalities hold arbitrarily close to either kappa endpoint; no derivative of K_j at u=0 was required.

## Sharp uniform bookkeeping of the physical coordinate

For completeness the exact coefficients are
  a0=(1-kappa)(1-kappa^2)(2N kappa+1),
  a1=(1-kappa)[2N kappa(1+2kappa)+kappa+2],
  a2=2N kappa^2.
Their log curvatures in v are bounded above by 1: the endpoint factors have nonpositive log curvature, and the remaining positive degree-at-most-two polynomial's log curvature is the variance of its tilted exponents, at most one. Their slopes lie between -2kappa/(1-kappa) and 2, since 2kappa^2/(1-kappa^2)<=kappa/(1-kappa). Thus the slopes of a_i L_(4-i) lie in
  [-4-2kappa/(1-kappa), 2],
with each curvature <=1. The log-sum curvature is the average of component curvatures plus slope variance. A variable in an interval of width W has variance at most W^2/4, so after adding the prefactor (1+kappa)^2 (log curvature <=1/2 and upper slope <=1), we get
  d_v log g_j <=3,
  d_v^2 log g_j <=3/2 + (6-4kappa)^2/[4(1-kappa)^2].
For u0=log X, dv/du0=1+kappa, d_u0^2 v=kappa(1+kappa), and 1-X=(1-kappa)/(1+kappa). Therefore
  (1-X)^2 d_u0^2 log g_j
  <= (3/2)(1-kappa)^2 + (6-4kappa)^2/4
       + 3kappa(1-kappa)^2/(1+kappa)
  <= 21/2 - 15kappa +(11/2)kappa^2+3kappa
  <= 21/2.
The last inequality uses 0<kappa<1. The original physical curvature adds the exact negative term -(j+2)X/(1-X)^2, so its sign is strict for X>=11/j when available. The slightly looser stated bridge X>=12/j can be paired directly with the proven compact left scaling on z=jX in [1,12] and the positive radial derivative on [0,1], to recover the eventual cofinite Gaussian one-peak result. No uniform finite j cutoff or all remaining finite-mode certificate is claimed.
