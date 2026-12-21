# Exact leading high-mode coefficient of an integer-rim odd-dimensional wheel

Use the same angular/radial normalization as hepp_wheel_harmonic_zeta_arithmetic.md. Write m for rim size, x=n+lambda, b_e for the integral rim power, k_e=b_e-1, K=sum k_e, beta_e=lambda-k_e>0, and C for the scalar wheel's outside Gaussian/Gamma prefactor. The coefficient below is for the normalized mode before C, and does not assume equal spokes or rims.

For each edge, let d be the absolute difference of two logarithmic radii. Beta integration of the closed finite stencil gives the following exact positive rearrangement, valid for x>k:
  
  sum_{j=0}^k b_{k,j}(n) exp(-2jd)
    = x (lambda-k)_k / k! * integral_0^1 t^(x-k-1) (1-t)^k (1-t exp(-2d))^k dt.

Indeed the denominator in each stencil coefficient is (x+j-k)_(k+1); use the beta integral and then the binomial theorem. Put d=u/x and t=exp(-v/x). Multiplying by x^(2k), the limit is (lambda-k)_k P_k(u), where
 
  P_k(u) = sum_{ell=0}^k binom(k,ell)(2u)^ell (2k-ell)! / k!.

This follows by dominated convergence: x(1-exp(-w/x))<=w for w>=0, and t^(x-k) gives exp(-(1-k/x)v)<=exp(-v/2) for x>=2k. The same bound is uniform in u after dividing by (1+u)^k.

In the cut wheel set each unanchored logarithmic radius to its new coordinate divided by x. The exponential exp(-n times the sum of rim absolute differences) tends to exp(-sum |Delta u_e|). All other, fixed radial exponentials now tend to one. They are bounded by exp(c sum |Delta u_e| / x), since the rim is connected and one coordinate is fixed to zero. The product of the above polynomial bounds times exp(-sum |Delta u_e|/2) is integrable, because sum |Delta u_e| controls every free coordinate. Thus the actual radial integral, not only its finite rational recursion, has the coefficient obtained from convolution of the m functions exp(-|u|) (lambda-k)_k P_k(|u|). The Jacobian is x^(-(m-1)).

With Fourier transform defined by integral f(u)exp(-i xi u)du, the transform of exp(-|u|)P_k(|u|) equals 2^(2k+1) k!/(1+xi^2)^(k+1). Proof by induction: for k>=1 P'_k(0)=P_k(0), so no delta term occurs under the second derivative, and coefficient comparison gives 2P'_k-P''_k=4k P_(k-1). The k=0 transform is 2/(1+xi^2). The Fourier convolution integral on the anchored rim therefore equals

  2^(1-m) binom(2(K+m-1), K+m-1) product_e [(lambda-k_e)_k_e k_e!],

using integral_R (1+xi^2)^(-r) dxi = pi binom(2r-2,r-1)/4^(r-1), with r=K+m. The angular factor C_n^lambda(1)(lambda/x)^(m-1) contributes leading coefficient lambda^(m-1)/(2lambda-1)! and power x^(2lambda-1-(m-1)). Therefore the normalized exact rational mode has nonzero leading term

  x^(2lambda-1-2(m-1)-2K)
    * lambda^(m-1)/(2lambda-1)!
    * 2^(1-m) binom(2(K+m-1),K+m-1)
    * product_e [(lambda-k_e)_k_e k_e!].

In the convergent W5 control at lambda=5/2 with all k_e=0, the coefficient is 21875/3072, matching the exact mode 21875/[192(2n+1)(2n+3)(2n+7)(2n+9)].

## Implication for the actual six-loop signed W5 aggregate

Here m=5, lambda=15/2, and minimal K=6 (sum rim powers 11). The x^-6 exact leading coefficient can be computed from a single signed sum over those minimum-K states with inexpensive products; no radial transfer or large rational interpolation is needed. More precisely, for each minimum state multiply its archived rational Gaussian prefactor by product_e [(lambda-k_e)_k_e k_e!], sum all signed state weights, then multiply the common binomial and angular factor above. In the unnormalized Gaussian prefactor Gamma(q-b_e)*(lambda-k_e)_k_e=Gamma(lambda); thus all dependence of this weighted sum on each rim index simplifies to k_e!. The remaining spoke Gamma factors use exact half-integer/doubled powers.

This computes the leading coefficient, not the finite mode sum. If the signed leading coefficient is zero, reflection-evenness forces O(x^-8), lowers the known tight numerator degree from 69 to 68 and replaces one mode condition by the degree bound. Even if nonzero, its exact value becomes an independent linear constraint in the same reconstruction. The executed leading coefficient is given below; the complete finite signed amplitude is still not evaluated here. No numerical approximation is used in the identities above.


## All higher inverse-mode coefficients are finite signed-simplex moments

The same centering gives a practical exact Taylor expansion around x=infinity, independently of the radial denominator recursion. Set h=1/x. Before the cut-spoke powers, each angular/radial rim term can be written as exp(-beta_e(l_i+l_j)) exp(-|u_i-u_j|) times x^(-2k_e) and the centered stencil. For u=|u_i-u_j|, its centered stencil is exactly

  (lambda-k)_k/k! * integral_0^infinity exp(-v)
     [2 sinh(h v / 2)/h]^k [2 sinh(h (v+2u)/2)/h]^k dv.

This follows from the prior beta integral with t=exp(-h v); all factors exponential in h(v+u) cancel. The expression is even in h; coefficients are explicit polynomials in u obtained by factorial moments in v. An unanchored vertex contributes exp(h gamma_i u_i), with gamma_i = 2a_i-beta_left-beta_right (the d=2q radial measure is combined with a spoke of position exponent q-a_i). The base kernel with a fixed anchor is invariant under simultaneous u_i -> -u_i, so the full vertex exponential is replaced by cosh(h sum_i gamma_i u_i). Fixed-dimension angular normalization provides a finite even polynomial after its leading power is factored. For sufficiently small complex h, the sinh ratios are analytic and bounded by w exp(|h|w/2), while each u_i is bounded by sum of absolute differences. These bounds leave strictly decaying exponentials in v and in absolute rim increments, uniformly in a small complex disk. Cauchy coefficient extraction therefore commutes with all integrals.

For each coefficient, expand the finite radial polynomial in the m oriented increments z_e=u_{e+1}-u_e, whose sum is zero; the transformation from the m-1 free coordinates to m-1 increments has absolute determinant 1. Choose signs sigma_e=sign(z_e). For a nontrivial sign partition P,N of the rim, write y_e=|z_e| and impose sum_P y_e = sum_N y_e = t. A polynomial monomial there is a constant times product y_e^p_e (times the known sign from odd signed increments). Its full radial integral is

  product p_e! * (m + sum p_e - 2)!
  / [ 2^(m+sum p_e-1) (|P|+sum_P p_e - 1)! (|N|+sum_N p_e - 1)! ].

Derivation: the two simplex integrations at common total t are ordinary Dirichlet moments with powers t^(|P|+sum_P p_e-1) and t^(|N|+sum_N p_e-1), followed by integral_0^infinity exp(-2t)t^(m+sum p_e-2)dt. Summing all 2^m-2 sign assignments gives the coefficient exactly as a rational expression. This shows the first J inverse-mode coefficients of a signed physical wheel package can be extracted analytically using only rim weights up to the first J exponents; in particular, no high-n radial recurrence is needed to compute these independent interpolation constraints. In this packet only the very first physical coefficient has been implemented; higher coefficients are an exact derivation, not evaluated numbers.

## Executed physical leading coefficient

The sparse-polynomial replay [exact sparse-polynomial replay](hepp_w5_global_leading_coefficient.py) exited 0. It checks all 30 Wick blocks and visits 1,638,653 qualifying raw product terms; the exact accumulated integer is 86951854080000. The full signed normalized W5 mode is therefore 4199/(2688 x^6)+O(x^-8), and its tight y=(2x)^2 numerator degree is exactly 69, with top coefficient D0*(4199/42). This is an independent reconstruction constraint, not a finite amplitude value.

Root independently reproduced the same integer, qualifying term count, 30 blocks and normalized rational coefficient in a bounded-memory cold run.
