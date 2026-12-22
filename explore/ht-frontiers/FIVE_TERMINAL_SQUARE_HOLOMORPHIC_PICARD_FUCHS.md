# Exact Picard–Fuchs equations of the square-family holomorphic CY3 period

The pure compact Ω period local system has the order-four operator displayed below. The specific real doubled-simplex holomorphic period is relative at its four vertex exceptions and has exact minimal **homogeneous order five** (inhomogeneous order four). This distinction is essential. Everything concerns ordinary periods of the resolved square-family CY3, not the separate weighted spectral density.

## Identification with the existing orphan double-octic operator

The compact operator below is **not a previously unknown Picard–Fuchs operator**. After division by 4 its Euler form agrees coefficient by coefficient, with parameter h=t, with arrangement no. 70 in Appendix C of [Cynk and van Straten, *Picard–Fuchs operators for octic arrangements I (The case of orphans)*, CNTP 13 (2019), p. 42](https://download.uni-mainz.de/mathematik/Algebraische%20Geometrie/DvS-Publikationen/vanStraten_Picard-Fuchs%20operators%20for%20octic_CNTP_13_01_A01.pdf#page=42). This is equality of operators; no birational identification of families is inferred from it. The graph calculation identifies how this known compact operator arises from an actual zero-cycle HT tree and computes the nonzero forcing of its specific relative holomorphic period. The separately normalized weighted cut and full amplitude have the [orders certified here](FIVE_TERMINAL_SQUARE_EXACT_ORDERS_AND_SP4.md).

## Exact recurrence and the finite boundary forcing

Normalize the unweighted simplex expectation E₀ by Dirichlet(1/2,1/2,1/2,1/2). Write
\[
G_0(h)=E_0[Q^{-1/2}(1+hQ)^{-1/2}],\qquad \theta=h\partial_h .
\]
Under square antipodal coordinates R=1−Q=m²U+(1−m)²V with m uniform and U,V independent arcsine. For r_n=E₀ R^n the exact beta duplication identity is
\(\sum (2n+1)! r_n z^n/(4^n n!)=[{}_2F_0(1/2,1/2;;z)]^2\).
The formal symmetric-square equation gives
\[
 n(2n-1)(2n+1)r_n-(3n^2-3n+1)(2n-1)r_{n-1}+2(n-1)^3r_{n-2}=0 .
\]
After shifting n by 2 this gives a moment-test operator \(\mathscr L=(1-q)^2P_2(T)+(1-q)P_1(T)+P_0(T)\) with \(T=(q-1)\partial_q\), \(P_2=(w+2)(2w+3)(2w+5)\), \(P_1=-(3w^2+9w+7)(2w+3)\), \(P_0=2(w+1)^3\). It annihilates expectation of any polynomial test and hence any smooth C³ test, by integrating polynomial approximations to the third derivative. Its action on \(q^s\) is \(\sum_{j=-2}^2p_j(s)q^{s+j}\), with
\[
\begin{split}
p_2&=(s+2)(2s+3)(2s+5),\quad p_1=-(2s+3)(7s^2+18s+13),\\
p_0&=18s^3+39s^2+34s+11,\quad p_{-1}=-s(10s^2+3s+2),\\
p_{-2}&=s(s-1)(2s-1).
\end{split}
\]
At q=0 the density is \(c q^{1/2}+O(q^{3/2})\) with \(c=2/\pi\): at each of the four simplex vertices the radial Dirichlet integral contributes \(\Gamma(2)/[\Gamma(1/2)\Gamma(3/2)]\prod_{j\ne i}L_{ij}^{-1/2}=1/(2\pi)\), since its three squared chords are 2,2,4. Expanding the analytic radial simplex density gives the stated remainder. The coefficients of \(\partial_q^3,\partial_q^2\) in \(\mathscr L\) near zero are \(2q+O(q^2),3+O(q)\), read from \(p_{-2}\). For s=n−1/2, n≥2, cutoff errors are O(ε^(n−1)) and vanish. At n=1 the leading integrand itself cancels, but a nonzero integration-by-parts boundary term remains. For q^1/2 the Green sum at the lower endpoint equals −c/2: evaluate
\(\rho A_3\phi''-(\rho A_3)'\phi'+(\rho A_3)''\phi+\rho A_2\phi'-(\rho A_2)'\phi\)
with leading \(\rho=c q^{1/2}, A_3=2q,A_2=3\). Thus the actual expectation of \(\mathscr L[q^{1/2}]\) is +c/2. This calculation is local with a smooth cutoff around zero and the rest treated by the smooth moment identity; no other endpoint contributes.

Set \(L=\sum_{j=0}^4h^j b_j(\theta)\) with
\[
\begin{array}{ll}
 b_0=4w^2(w-2)(w-1)^2,& b_1=w^2(w-1)(28w^2-12w+7)/2,\\
 b_2=w(2w+1)(36w^3+24w^2+17w+3)/4,&
 b_3=(2w+1)^2(2w+3)(10w^2+13w+6)/8,\\
 b_4=(2w+1)^2(2w+3)^2(2w+5)/16 .
\end{array}
\]
Substitute the binomial coefficients of G0 into the moment recurrence: at index N≥4 use s=N−5/2, multiply jth coefficient by \((-1)^j(N+1/2-j)_j N^{\underline4}/N^{\underline j}\), cancel common factor (N−3)(2N−1)/2, and replace N by w+j. The h^0,h^1,h² equations vanish trivially. At h³ the same polynomial ratios give boundary multiplier −3/4 on the expectation +c/2. Therefore
\[
 L G_0=-3h^3/(4\pi).
\]

## Exact rational division and compact operator

Define
\[
 R_\Omega=
 2(h+1)^2(h+2)\theta^4+8(h+1)(h^2+h-1)\theta^3
 +(22h^3+26h^2+3h+8)\theta^2/2 +h^2(6h+5)\theta
 +3h^2(3h+2)/8 .
\]
The following exact skew-operator identity (apply \(\theta a=a\theta+h a'\)) holds:
\[
 (\theta-3)L=(\theta-3+3h/[2(1+h)])\,(1+h)(\theta-2)R_\Omega .
\]
Coefficient verification can use left division by \(\theta+r\), \(r=-3+3h/[2(1+h)]\), and then by \(\theta-2-h/(1+h)\): for a quotient with coefficients c_j, the next coefficient is \(c_{j-1}=s_j-(\theta+r)c_j\), beginning with the leading coefficient, and the residual scalar vanishes identically. The order-five first quotient is exactly \((1+h)(\theta-2)R_\Omega\). Its θ coefficients in ascending order are \(9h^3(h+1)/8,\ 3h^2(h+1)(19h+2)/8,\ (h+1)(34h^3+10h^2-3h-16)/2,\ (h+1)(38h^3+26h^2+3h+40)/2,\ 2(h-1)(h+1)^2(5h+8),\ 2(h+1)^3(h+2)\).

For rigor identifying the actual quotient, use Euler formal adjoint with respect to dh/h, \(\theta^\dagger=-\theta\). L is Fuchsian with finite singular locations 0,−1,−2 only (its leading θ coefficient is \(2(h+1)^3(h+2)\)). The exponents for L itself at those points are {0,0,1,1,2}; {0,1,1/2,1/2,1/2}; {0,1,1,2,3}; at infinity {1/2,1/2,3/2,3/2,5/2}. Consequently a hyperexponential adjoint solution uses finite exponents at 0 in {0,−1,−2}; at −1 in {1,0,1/2}; at −2 in {3,2,2,1,0}; allowed powers \(h^k\) at infinity are \(k\in\{-7/2,-5/2,-3/2\}\) (top h^4 polynomial and θ-adjoint shift). These follow equivalently by direct dagger indicial test. Logarithmic derivative of a hyperexponential is rational, its ordinary-point extra zeros contribute nonnegative integer polynomial degree, and no exponential part is compatible with regular infinity. Parity forces half-integral −1 exponent exactly 1/2, so the lowest finite sum is −3/2 and only candidate is \(h^{-2}(1+h)^{1/2}\); direct substitution verifies it. For \(S=(\theta-3)L\), \(S^\dagger=L^\dagger(-\theta-3)\). Applying −θ−3 to a hyperexponential yields zero or another hyperexponential. Solving the exact first-order preimage gives basis lines h^-3 and \(h^{-3}(1+h)^{3/2}\); mixtures with both coefficients nonzero have distinct scalar monodromy under the loop around −1 and are not hyperexponential. Therefore only those two left factors of S exist.

Geometric relative order upper is five (compact Ω lies in its rational rank-four CY-type summand, and the selected boundary Tate sector has rank at most one by D4 signed transitive vertex permutation). The lower order is at least five: the exact holomorphic moment bridge detects the rank-four Sp4 constituent, and the nonzero integer power at infinity below cannot occur in its all-half-integer local spectrum. Thus the exact order-five annihilator must be the right quotient by one of these two left factors. The first would leave L, which is not homogeneous on G0 by the exact boundary forcing. Hence the second is correct and \((\theta-2)R_\Omega G_0=0\).

## Exact coefficient, nonsplit relative extension, and compact periods

The coefficient in \(R_\Omega G_0=k h^2\) follows at infinity with controlled derivatives. Write
\[
 G_0=h^{-1/2}E_0[Q^{-1}]+\Delta(h),\qquad
 \Delta=\int\rho(q)q^{-1/2}[(1+hq)^{-1/2}-(hq)^{-1/2}]dq.
\]
For each fixed Euler derivative \(j\), rescale \(y=hq\). The derivatives \((y\partial_y)^j[(1+y)^{-1/2}-y^{-1/2}]\) are O(y^-1/2) at zero and O(y^-3/2) at infinity. Split at fixed small q; on the small part \(\rho(q)q^{-1/2}=c+O(q)\) is uniformly bounded and tends to c, while on the large part after multiplying by h the difference is O(h^-1/2) times an integrable density. Dominated convergence and integration by parts in y give
\(\lim_{h\to+\infty}h\theta^j\Delta=-2c(-1)^j\), since the base integral is −2. Thus the actual integer term is −4/(πh) with the corresponding differentiated bounds. The leading h³ coefficient in RΩ evaluates to 0 on exponent h^-1/2 and to 1/8 on exponent h^-1. Therefore
\[
 R_\Omega G_0=-h^2/(2\pi).
\]
(Restore the unweighted Dirichlet mass only if using its unnormalized Ω period.)

No rational subtraction solves this inhomogeneous equation. Its finite indicial roots are 0:{0,0,1,1}, −1:{0,1/2,1/2,1}, −2:{0,1,1,2}; no rational function with a finite pole can map to the polynomial RHS, since each local leading order shift is nonpositive and negative indicial roots are absent. Thus a rational particular would be polynomial. The top h³ indicial roots at infinity are {1/2,1/2,3/2,3/2}; an integer-degree nonzero polynomial instead produces order h^(degree+3), not h². No algebraic particular exists either, by taking trace divided by degree from a finite extension. The relative extension is nonsplit in exactly this sense.

Absolute Ω periods belong to the rank-four simple compact VHS. They span its full four-dimensional period germ space by irreducible equivariance and \(\Omega\neq0\). A nontrivial branch difference of the raw relative G0 around h=−1 (verified by the holomorphic bridge) has zero relative boundary because the four vertex surfaces are trivial there, hence is an absolute period. Its monodromy orbit generates the full four-dimensional absolute period space. Every raw branch difference is killed by RΩ because \(R_\Omega G_0\) is single-valued rational; hence these four absolute periods exhaust its kernel. This also distinguishes the exact compact operator from the earlier Q4 acting on a weighted spectral normalization. The rational bridge \(T_\Omega=8h(1+h)\partial^3+(16+28h)\partial^2+12\partial\) and \(T_W=(4+6h)+2h(1+h)\partial+(3/2)P\) (P the rational Euler-Green primitive operator) give identical outputs on the paired absolute solution spaces. A direct rational gauge can be recovered by companion/Krylov row inversion; equality of the operators is not asserted.