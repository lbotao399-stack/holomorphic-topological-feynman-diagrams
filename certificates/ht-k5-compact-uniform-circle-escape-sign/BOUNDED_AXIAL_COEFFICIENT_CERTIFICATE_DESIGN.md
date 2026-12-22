# Bounded directed certificate design for the actual signed axial coefficient

This is a no-run design for the original fixed rational-template axial v^4 coefficient, with all marks and their original fixed true-side beta weights. It does not assume nonzero sign. The underlying positive rows are exactly those of AXIAL_DUAL_POSITIVE_MOMENT_KERNEL.md:
    I_e,n = integral_R^2 |p-s|^5 rho_e(p) rho_n(s) dp ds,
    rho_e(p)=product_i qtilde_i(p)^(-e_i/2),
    rho_n(s)=(1+s^2)^3 product_i qtilde_i(s)^(-n_i/2).
The original fixed constants, including 2^(-7), the appropriate A_i powers, f_k(D_m), and signed +1/4 or -1/2 row weight, multiply the matching positive quantity only after it is bounded. The normalized orientation, original folded constants and true phase remain as previously recorded.

## Exact input checks and one shared compact grid

In the symmetric reference used in the fixed-curve proof the outer Poincare coordinates are (-19392 +/- 201 i)/25857 and the middle is 3/4. Thus lambda_M=1/7 and
    lambda_outer=(45249 ∓ 201 i)/(6465 ± 201 i).
Direct integer comparison gives Re lambda_outer>6, |Im lambda_outer|<1/4 and |lambda_outer|<7. In particular at all |u|<=P=256/7 the nearest complex pole of either density is no nearer than d(u)=sqrt(u^2+1/49): for the outer pole pairs,
    qtilde_outer(u)-d(u)^2
       = |lambda_outer|^2-2 Im(lambda_outer)u-1/49
       >36-P/2-1/49>0.
The middle lambda gives equality in the nearest-pole bound, and the numerator (1+u^2)^3 roots also lie no nearer than this bound. These rational input checks can be reasserted before any run.

Use the common compact square [-P,P]^2 with one shared 40-cell grid in either variable: eight equal central cells on [-1/7,1/7], and two equal subdivisions of each dyadic shell [2^j/7,2^(j+1)/7], j=0,...,7, on each sign. At every real cell center u0 the half width h is at most d(u0)/4. The analytic branch of either original density on |z-u0|<=d(u0)/2 is therefore determined by the real positive center value. It admits the respective centered uniform upper M_e=2^7 rho_e(u0) or M_n=2^13(3/2)^6 rho_n(u0), using the linear complex factors of the quadratic denominators and the numerator.

A degree-32 Taylor polynomial with directed dyadic coefficients has absolute analytic remainder no larger than M_e/2^32 or M_n/2^32 on the cell, since h is at most half the analytic radius. This is a conservative explicit floor for the proof budget, about 3e-8 times rho_e(u0) and 2.18e-5 times rho_n(u0), before coefficient rounding. Expand the original fixed rational q powers by their generalized binomial series at each center; all coefficients relative to the separately directed algebraic center factor are rational. Round interval endpoints outward to e.g. 160-bit dyadic bounds. If a lower density polynomial is not positive on a cell, replace it by a certified zero lower on that cell rather than integrating products of negative bounds.

## Rationalizable first side and deterministic polynomial oracle

Each of the 18 monomials has a rationalizable first side: E rows and A exp(+X) can use the n side (one odd quadratic power); A exp(-X) use the e side. Its exact Euler rational primitive gives the six zeroth-to-fifth compact cumulative moments, with consistent real branch across the full interval and algebraic moving endpoint. At a fixed outer variable the inner conditional kernel is its complete degree-five moment polynomial plus twice the positive truncated |p-s|^5 primitive at the moving diagonal. An implementation may call this exact rationalizable-primitive oracle, with directed paired logs as needed. To avoid root/branch coding costs, the same certified density-polynomial moments give a small alternative interval oracle on the identical compact owner.

On rectangular grid pairs away from the diagonal, the sign of p-s is fixed, so its degree-five polynomial contraction is exact on the directed polynomial envelopes. Cache for each density the six prefix/suffix moments across cells. Then for each outer cell all off-diagonal cells are handled by these six prefix/suffix moments, not by a two-dimensional grid evaluation. The single diagonal cell is split along p=s and integrated exactly for products of the two density polynomials and either sign of (p-s)^5. For example reference-triangle moments integral_(0<=s<=p<=1) p^a s^b dp ds = 1/[(b+1)(a+b+2)], after the affine cell map. Carry the true factor |p-s|^5 into every polynomial contraction. This is at most 18 times 40 local diagonal products and cached one-dimensional moment work. It is not sample-based angular integration and never reruns the graph or a broad placement mesh.

## Exact strip accounting and an explicit corner uncertainty

Do not discard the entire exterior by a loose strip bound. In a strip where only one coordinate exceeds P in absolute value, p-s is fixed-sign on each half-strip, so the original integral is exactly the polynomial sum of its signed first six tail moments times the other coordinate's compact moments. Opposite-sign exterior corners likewise factor exactly. All half-line moments can be directly bounded analytically: substitute u=+/-1/t. The order-ell moment becomes a signed integral on [0,1/P] of u^(5-ell) times a product of inverse powers of 1-2 b_i (±u)+|lambda_i|^2 u^2 (also the known (1+u^2)^3 factor for n). The exponent is nonnegative for 0<=ell<=5. Using the disk |u|<=1/14, the denominator factors are uniformly separated from zero since max |lambda_i|<7; 1/P divided by that radius is below .4. A degree-32 Taylor sum and a geometric Cauchy tail is a directed one-dimensional moment recipe. Sum both exact half-strip directions and opposite corners matching the original compact square; no exterior contribution is assigned twice.

The only deliberately unresolved domain is the two same-sign corners where both coordinates are outside. Put Lambda=max|lambda_i|<7. Then for |u|>=P,
    rho_e(u) <= C_e |u|^-7, C_e=(1-Lambda/P)^(-7)<5,
    rho_n(u) <= C_n |u|^-7,
    C_n=(1+P^(-2))^3 (1-Lambda/P)^(-13)<20.
Using |p-s|^5<=16(|p|^5+|s|^5) and the two half-line zeroth and fifth moment bounds, the absolute corner budget is no larger than the safe full double-tail bound
    64 C_e C_n / (3 P^7) < 3e-8
per raw positive row. This is an uncertainty allowance, not a signed deduction. Since each uncomputed original row contribution is nonnegative before its coefficient, it can be carried as [0, this cap] and paired with its actual sign later. The final sign cannot be inferred if the sum of weighted corner allowances, degree-32 polynomial envelopes, tail moment bounds, interval rounding and the original fixed beta enclosures is wider than the signed margin. The 3e-8 figure is not the whole normalized physical error; original row factors must multiply it.

## Bounded review and stop condition

Default design: P=256/7, 40 shared cells, degree 32 and 160-bit directed coefficients, every one of the 18 prescribed monomials, one selected fixed k=1 template; no adaptive enlargement or retries without another review. The expected operation size is about 18*40 times a few thousand short dyadic coefficient/products, with prefix-moment work linear in the cell count. A compiled or idiomatic integer-directed implementation could plausibly fit a single 30-second / 512 MiB pilot, but this is an estimate, not measured. Review the Euler-versus-polynomial implementation, verify each normalization and each outgoing enclosure exactness, and stop at the first resource limit or final straddle. A compact sign or an inconclusive whole interval must not be presented as a whole axial coefficient sign. Even a definite axial coefficient would not prove the full radial/Haar or graph sign.

No code execution, new broad quadrature, numerical sign inference, or public action is part of this design.
