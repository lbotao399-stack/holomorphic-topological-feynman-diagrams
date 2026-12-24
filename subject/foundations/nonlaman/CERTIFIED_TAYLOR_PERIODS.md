# Constructive certified evaluation of every bare deficit-one scalar Taylor period

This is an algorithmic corollary of [pinned rigidity](PINNED_RIGIDITY.md) and the [pure](PURE_UNIVERSAL_CONVERGENCE.md) and [mixed](MIXED_UNIVERSAL_CONVERGENCE.md) convergence theorems for the bare \((2,0)\) and \((1,1)\) scalar position sectors. It computes any fixed source Taylor coefficient to any prescribed absolute accuracy (for exact rational/algebraic terminal data after separating the explicit radial and normalization constants), not a fast polynomial-time algorithm and not a general elementary closed-form recognition theorem.

## Endpoint singularities can be removed in each chart

In a Hepp sector write the ordered conductances in successive ratios \(t_2,\ldots,t_{2m}\in(0,1)\) after removing the common maximal scale. With \(J_i\) the nested weak tails, factor the monomials
\[
D=\big(\prod t_i^{d_i}\big)\widetilde D,\qquad
F=\big(\prod t_i^{f_i}\big)\widetilde F,\quad
d_i=\operatorname{val}_{J_i}D,\quad f_i=\operatorname{val}_{J_i}F.
\]
Greedy bases attain all those tail minima simultaneously for each tree polynomial, so \(\widetilde D,\widetilde F\) have positive integer coefficients and constant term at least 1. In particular, for \(T_D=\widetilde D(1,\ldots,1)\) and \(T_F=\widetilde F(1,\ldots,1)\),
\[
1\le \widetilde D\le T_D,\qquad 1\le\widetilde F\le T_F
\]
on the entire closed cube. Harmonic voltages have polynomial Cramer numerator over \(D\); boundedness on each weak tail implies that their numerators are divisible by the same ratio monomial, so only \(\widetilde D\) stays in their denominator. A finite Taylor coefficient of the harmonic phase can thus be extracted by ordinary polynomial operations over powers of \(\widetilde D\); this does not change any endpoint power.

For each homogeneous angular/Wick coefficient the convergence proof gives tail margins at least 1 in pure type or \(1/2\) in mixed type. Once the sector Jacobian is included, each numerator monomial has every ratio exponent at least 0 (integer) in pure type and at least \(-1/2\) (half-integer) in mixed type. In mixed type set \(t_i=u_i^2\) for every ratio, so even the weakest exponent becomes a nonnegative integer after the extra \(2u_i\) Jacobian. The remaining denominator functions are still polynomials restricted to a compact cube with positive constant coefficient. Consequently each coefficient is a finite sum of integrals of the form
\[
K\int_{[0,1]^{2m-1}} N(u)\,\widetilde D(u)^{-a}\widetilde F(u)^{-b}\,du,
\]
where \(N\) is a regular polynomial (signs allowed), \(a,b\) are nonnegative integers or half-integers, and \(K\) is an explicit radial/normalization factor. Vanishing cases return zero directly from rigidity. The formula is not obtained by simply dropping divergent terms; the two degeneration arguments ensure each stated polynomial has nonnegative exponents after the square-root substitution.

## Certified rational-polynomial integration

For \(g=\widetilde D\) or \(\widetilde F\), write \(T=g(1,\ldots,1)\), \(y=1-g/T\), and \(q_g=1-1/T<1\); on the cube, \(0\le y\le q_g\). If \(a>0\), use
\[
g^{-a}=T^{-a}\sum_{n=0}^{\infty}\frac{(a)_n}{n!}\,y^n.
\]
The sum converges uniformly. Its truncation at \(N_0\) incurs an explicit pointwise error bound
\[
\epsilon_a(T,N_0)
=T^{-a}\frac{(a)_{N_0+1}}{(N_0+1)!}
 \frac{q_g^{N_0+1}}{1-q_g\max(1,(N_0+1+a)/(N_0+2))}
\]
whenever that denominator is positive. This is the geometric majorant for successive omitted coefficients. If \(T=1\) or the exponent is zero, use the exact constant with error zero. The truncation approximant is nonnegative and no greater than \(g^{-a}\le1\). Therefore approximating both denominator powers and multiplying them incurs uniform error at most \(\epsilon_a+\epsilon_b\). The resulting polynomial multiplied by \(N\) is integrated exactly monomial by monomial, using \(\int_{[0,1]^n}u^\alpha du=\prod_i (\alpha_i+1)^{-1}\). The numerical error is at most \(|K|(\sum |\mathrm{coeff}\,N|)(\epsilon_a+\epsilon_b)\) per sector and coefficient, including algebraic outward rounding if needed. Adding absolute error budgets over all sectors gives a certified global interval.

For an entire amplitude at a fixed bounded source vector the exponential phase can also be truncated with the usual Taylor remainder using \(0\le p\le1\), though finite Taylor-period computation does not require this. The method's complexity can be poor: exhaustive edge orderings are factorial and the binomial convergence slows when \(T\) is large. This is a constructive arbitrary-accuracy evaluator, not evidence that a period is rational or belongs to any specific zeta basis.


## One-path calibration of the certified error rule

In either type, after the known angular and Gamma constant is factored out, the single length-two path's first source coefficient reduces in the two ordered charts to
\[
2\int_0^1 (1+u)^{-2}du=1.
\]
In pure type the removed constant is \([\bar z,\lambda]/R^2\); in mixed type it is \(-\sqrt{\pi}\,u_{\mathrm{terminal}}\lambda/(2R)\). These follow from the inverse-width two-edge Laplacian \(D=c_1+c_2\), effective conductance \(F/D=c_1c_2/(c_1+c_2)\), and the corresponding single angular source bracket. With \(T=2,\ a=2,\ y=(1-u)/2\), the polynomial truncation at \(N_0\) evaluates exactly to \(1-2^{-N_0-1}\) after summing the two charts; the per-chart binomial tail bound above yields total error at most \((N_0+2)^2/[2^{N_0+1}(N_0+1)]\). The exact discrepancy \(2^{-N_0-1}\) is smaller, as expected for a uniform bound. This calibration is only a normalization/error-rule check; it is not a new computed period.
