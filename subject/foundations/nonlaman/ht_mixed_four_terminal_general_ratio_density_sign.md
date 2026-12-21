# General separated middle-threshold ratios: uniform decrease above 9/5, with exact counterexample

For the actual single-phase matched zeroth log coefficient, rescale the pin lengths by a>0 and write b=b_original/a>1, c=c_original/a>b, t=b/c∈(0,1). The canonical phase is ξ=(a+b_original)β/2, held fixed under that rescaling. For all ratios **b≥9/5** the interior derivative-pushed phase density is strictly decreasing on 0<x<1, for every c>b. This extends the old b=2 sign mechanism. It does not extend to all ratios: at b=3/2, c=15, x=1/2 the same density is strictly increasing locally. This concerns the named zeroth middle-threshold matched branch, not the full phase or h-monodromy graph.

## Exact generalized rectangle and Bernstein certificate

Insert a=1 and symbolic b into the previous ordinary finite-rectangle extraction for V_j, with reciprocal pin τ=1/c=t/b. Write
L=[b+bt−(b+1)tx]/(b−t), P=x(1−x)L, Y=√P.
Up to the single positive scalar extracted from the physical angular integral, the numerator for the pushed t-integral after using u=x·(source integration variable) is
v_j=(1−t)[2/(1+b)]^j V_j(1−x,t/b)L/x^(j+1).
The factor 1−t is positive and hence harmless for sign. Define d(v)=v'−vP'/(2P), differentiating in x, and the same two rows as before,
A=Σ_(j=0)^3(−1)^j j!v_j,
B=x(v1−4v2+18v3)+x²(−d(v2)+9d(v3))+x³d²(v3).
Then the derivative of the interior density, divided by its positive normalization, is (d(B)−A)/Y. This follows by applying the j distribution derivatives to u^j∫_u^1 v_j/Y on the open interval, so no assumptions about endpoint finite parts enter the sign calculation.

The exact generalized rectangle gives
d(B)−A = Z(x,t;b)/[96(b−1)(x−1)^3((b+1)tx−bt−b)^2].
The denominator is strictly negative on the open chart. The numerator has bidegree (6,3) in (x,t). Its 28 Bernstein coefficients are polynomials in b; the standalone replay computes them directly from the rectangular weights. With b=9/5+h each of these has nonnegative power coefficients in h, and the (0,0) Bernstein coefficient is 32 b⁴(b−1)>0. Since that Bernstein basis term is strictly positive in the open square, Z>0 for all allowed h,x,t, proving strict decrease.

There is a modest algebraic refinement: after the same check with b=7/4+h, every Bernstein entry except (2,0) still has all coefficients nonnegative. The sole excluded entry is 4b²(21b³−55b²+34b−4)/5, and its cubic has a unique zero b_* in (7/4,9/5) and is strictly increasing thereafter (its derivative is positive and increasing for b≥7/4). Hence b≥b_* also suffices. Neither b_* nor 9/5 is asserted a sharp transition; the certificate provides sufficient conditions only.

## Exact counterexample

At b=3/2, t=1/10 (c=15), x=1/2, the numerator is Z=−757/25600 by exact rational substitution. The negative denominator and positive Y imply a truly positive derivative there, not a zero Bernstein coefficient or an unspecified boundary pathology. Thus the whole positive-ratio monotonicity claim fails for the actual separated physical rectangle. No zero count or additional bifurcation at this named counterexample is inferred merely from local increase.

