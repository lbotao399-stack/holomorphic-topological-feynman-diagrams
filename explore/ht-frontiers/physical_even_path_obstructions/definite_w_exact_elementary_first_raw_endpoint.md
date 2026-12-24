# Entire positive old W endpoint by elementary one-variable masters

## Physical convention and scope

Use the actual published fixed-source ten-loop strict witness with ξ0=1000 and g0=1, after the unrestricted positive integration of its five added/return widths. Strip exactly the same nonzero global normalization/orientation factor as in the published unrestricted width packet. Use the original raw physical four old marked widths X,Y,Z,W. The reduced density with respect to their raw Lebesgue measure is
\[
  P_*(X,Y,Z,W)\,a(X,Y,Z,W)^{-17/2}d(X,Y,Z,W)^{-7}.
\]
Here a is the original old deletion determinant, d the original old return-contraction cofactor, and P_* is the actual signed numerator, not its absolute or an artificial sample. In the integer checker's convention
\[
 P_*=(1260\cdot765765)^{-1}\sum_{j=0}^6 B_j a^j d^{6-j}\, (90090,12012,3696,2016,1792,2560,6144)_j,
\]
where B_j are integral coefficients after the 1260 common-denominator cube moments, division by b D^5, and coefficient extraction in b. The individual degree of P_* in each raw old variable is at most 13 (at most 7 for each B_j, plus six affine determinant factors). The [full positive W fixture](definite_w_full_positive_fixed_three_directed_check.md) independently reconstructs and checks the actual signed polynomial. The common exact degree bound follows from the published D⁵ quotient and two multiaffine original determinants.

This result integrates **all of the old raw W positive axis** at fixed raw X,Y,Z; it is not the scalar final all-old-width value. The moving-W function obtained by first integrating X,Y,Z is a different ordering: the usual non-Liouvillian monodromy of that function is not contradicted by elementary integration of W at fixed exterior widths.

## Lemma and exact master

At fixed complementary widths put a=a0+a1 W, d=d0+d1 W, and P_*=Σ_{n=0}^{13}p_n W^n. Let A be the positive old deletion Gram matrix with W-column removed, u the W cycle column and e the return cycle column in raw units. Both are independent, and A is positive definite even when the 3 other old marked widths are zero: the complementary fixed-positive columns span the old cycle space. By the rank-two determinant lemma,
\[
\begin{split}
a_0&=\det A, &a_1&=a_0(u^T A^{-1}u),\\
d_0&=a_0(e^T A^{-1}e), &d_1&=a_0[(u^TA^{-1}u)(e^TA^{-1}e)-(u^TA^{-1}e)^2].
\end{split}
\]
The four coefficients are strictly positive; d1>0 follows from strict Cauchy–Schwarz. In particular
\[
  a_1d_0-a_0d_1=a_0^2 (u^T A^{-1}e)^2\ge0.
\]
Set κ=(a1 d0−a0 d1)/(a0 d1), which is independent of any scaling convention for a or d. Substituting v=√(a0/a) gives W=(a0/a1)(v^{-2}−1), d=(a0d1/a1)v^{-2}(1+κv²) and |dW|=2(a0/a1)v^{-3}dv. Exact all-W result:
\[
2a_0^{-17/2}(a_0d_1/a_1)^{-7}
\sum_{n=0}^{13}p_n(a_0/a_1)^{n+1}J_n(\kappa),
\qquad
J_n(\kappa)=\int_0^1
 \frac{v^{28-2n}(1-v^2)^n}{(1+\kappa v^2)^7}\,dv.
\]
The n=13 endpoint is v² at zero, hence absolutely harmless. At κ=0, J_n= B(29/2−n,n+1)/2 exactly; for κ>0 this positive master is elementary, not elliptic. Indeed expand (1−v²)^n and each v^{2j}=κ^{-j}((1+κv²)−1)^j. Powers (1+κv²)^l with l≥0 integrate as polynomials; negative powers use I_1=arctan(√κ)/√κ and for j≥2
\[
 I_j=\frac{1}{2(j-1)(1+\kappa)^{j-1}}
      +\frac{2j-3}{2(j-1)}I_{j-1}.
\]
This identity follows by differentiating v/(1+κ v²)^{j-1}. The arctangent expression should not be used literally at κ close to zero due to unstable alternating expansions. The original master is continuous there by dominated convergence.

A cancellation-free exact alternative is
\[
 J_n=\frac{B(29/2-n,n+1)}{2(1+\kappa)^7}
 \sum_{k\ge0}\binom{k+6}6\lambda^k\frac{(n+1)_k}{(31/2)_k},
 \qquad \lambda=\frac{\kappa}{1+\kappa}.
\]
This follows from v²=t and the positive expansion of (1−λ(1−t))^{-7}. After the first omitted coefficient T_K, use remainder [0,T_K/(1−q_K)] whenever q_K=λ(K+7)/(K+1)<1, since successive term ratios are at most q_K. Each beta and series coefficient is rational for rational input κ. This yields directed W evaluation with signed p_n outside; it is not a sign-definite assertion about P_*.

## Joint absolute Fubini

Compactify **original raw old coordinates** each by W_i=9u_i/(1−u_i). Both a,d are positive multiaffine; the 16 normalized compact Bernstein vertex controls of each are exactly in [1,130]. This was independently checked using fixed old deletion Gram and its e-quotient rank-four determinant coefficients. Because the exponent sum of a,d is 31/2 and the individual numerator degree is ≤13, the four-dimensional compact measure has a factor ∏(1−u_i)^{1/2} in each monomial. The remaining term is a bounded continuous numerator control over positive compact determinants. Thus even replacing P_* by its finite sum of absolute monomial terms gives a finite old four-width integral. Fubini and the orientation-preserving positive integration measure justify the exact W first elimination after the established unrestricted five-width Fubini. No analytic continuation is used for this identity on the positive real domain.

For a finite uniform conditioning proof, both a1/a0 and d0/d1 are ratios of positive multiaffine functions in X,Y,Z. Compactifying with the same denominator on numerator and denominator expresses each ratio as a convex combination of its eight vertex ratios. An exact safe upper bound for κ from the two separate maxima is 1169. This is not a good global estimate for the positive series rate, but localized vertex ranges can improve it. All four old coordinate candidates admit the same elimination; estimates for κ by the same method choose x (bound 503), y (669), z (670), then w (1169). No numerical claim for the outer three-dimensional integral.

Raw w-fibre coefficient rows (corner order xyz=000,001,010,011,100,101,110,111; columns a1,a0,d0,d1):
```
7051106067009000 6041079043003000 24089084023001 28115122040003
4034094101036003 4032081075019001 16078111048006 16085139078014
4042116110033003 4036090076018001 16088126052005 16108174083011
1013044055024003 2019053053015001 8047076037005 4033070050011
2029092091031003 3031085073020001 12049054018001 8039056025003
1017072113066011 2023079101045005 8042067035005 4025053044011
1021090125062008 2025089109046004 8047076038004 4033070046008
5030056038008 1013050070034004 4025045026004 4017022008
```
The product of the separate exact maxima equals 28381019402841202571502036000/24267147467810629410024000, which is smaller than 1170. Since κ is this ratio minus one before maximization, κ<1169.


Run `PYTHONPATH=code python explore/ht-frontiers/physical_even_path_obstructions/definite_w_exact_gram_replay.py` from repository root for the independent exact old Gram replay: both compact determinant controls, the W coefficient rows and κ bounds, the literal positive fixture, and independence of the W, Z, return columns. The exact elementary W+Z composition is in [the conic and dilogarithm proof](definite_w_then_z_elementary_conic_dilog.md).
