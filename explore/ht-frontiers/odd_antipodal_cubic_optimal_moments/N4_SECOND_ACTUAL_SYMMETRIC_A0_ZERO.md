# N4 has a second actual symmetric first-half zero

For the original signed N4 scalar with two direct pins e^(±iθ), rear subdivided pin at −1, write c=cosθ. The [certified regular first-half zero](N4_ACTUAL_SKEW_CURVATURE.md) lies near c=.9015, with negative A₁. This note proves a second actual A₀ zero in 0<c<1/2, by exact open-antipodal boundary evaluation and a continuity proof for its finite part. No next coefficient or simplicity is asserted at the second zero.

## Interior scalar tends to the boundary finite part as c↓0

In Cartesian coordinates X=Re Z, Y=Im Z, the affine triangle shares obey t_rear=(c−X)/(1+c), t_direct±=[(1+X)/(1+c)±Y/√(1−c²)]/2. Near the origin the weighted density is (c−X)_+^−1/2 times an analytic factor, jointly in c,X,Y, since both direct shares remain strictly positive. Limit c=0 is the actual boundary-origin triangle with antipodal direct pins. The outer integral away from a small fixed origin neighborhood converges by dominated convergence on the original fixed simplex.

For the local integral fix smooth symmetric coordinate cutoffs and first expand the analytic factor in even Y powers. For R=s+1/2, s=1,2, the kernel (X²+Y²)^−R pushes to a finite linear combination of fixed cutoff terms b_j(c,X)|X|^−2n, 1≤n≤s, a logarithmic term at the resonant Y degree, and a locally bounded remainder continuous in c,X. This follows directly by symmetric Taylor subtraction in Y and whole-line beta formulas for powers below the log threshold; the distribution identity is justified by continuation from a common absolute-convergence strip. All coefficients b_j are smooth in X, analytic near origin before the fixed cutoff. For each such b_j, subtract its X polynomial through degree 2n−1 on the local X interval. Those low polynomial terms are controlled by the exact full-line identity
FP∫_(−∞)^c (c−X)^−1/2 X^j |X|^−2n dX=0, c>0, 0≤j≤2n−1.
Indeed replace −2n by z and scale X=c u. The convergent strip −j−1<Re z<−j−1/2 gives the sum of two beta factors
B(z+j+1,1/2)+(-1)^j B(z+j+1,−z−j−1/2)
=B(z+j+1,1/2)(1−sec πz).
At z=−2n the double zero cancels the at-most-simple beta pole, giving zero. The cutoff correction away from X=0 converges ordinarily as c↓0. At c=0 the corresponding one-sided homogeneous full-line finite part is also zero: the power is nonresonant, integrable at infinity and its radial primitive has no constant. These statements agree with the two-dimensional prescription by starting with absolute convergence for each compact cutoff calculation and taking the same analytic continuation in the radial exponent. At c=0 this also defines the product with the one-sided share factor without multiplying arbitrary distributions.

The Taylor remainders after the X subtraction are continuous through c=0: after division by X^(2n) they are bounded and the translating integrable factor (c−X)_+^−1/2 converges in local L¹. The log term likewise converges: in |X|<r with 0<c≤2r the integral of the absolute logarithm times the translating half power is O(r^1/2(1+|log r|)), uniformly by scaling and Hölder (log lies in every finite L^p, the half power in L^q for q<2). Outside this small interval it is ordinary dominated convergence. Thus J₃ and J₅ individually tend to their exact boundary analytic-continuation finite parts. This is a fixed open-edge limit, not the two-forward thin limit.

## Exact directed boundary sign

At c=0, set x=−X≥0 and y=Y; the triangle is x+|y|≤1. The weighted measure is x^−1/2 √[(1−x)²−y²] dxdy/4. On each ray y=±m x, set x=u/(1+m), a=(1−m)/(1+m) and λ=3/2−2R. For the radial moment J_(2R), beta integration with analytic continuation gives
J_(2R)=2^(R−3/2)∫_(−1)^1 (1+a)^−1/2(1+a²)^−R Σ_(j≥0) [(-1/2)_j B_E(λ+j,3/2)/j!] a^j da.
The beta series can first be obtained in a range of absolute radial convergence and continued to R=3/2,5/2; the large-j tails converge locally uniformly in these parameters. At R=s+1/2 with s=1,2, all coefficients below j₀=2s−1 vanish by the denominator gamma pole. After dividing by π, first coefficients are 1/2 and 1/16, respectively. The exact ratio of successive coefficients is (j−1/2)(j+λ)/[(j+1)(j+λ+3/2)]. For j beyond the first negative coefficient, its positive absolute ratio is at most (j/(j+1))³ (multiply the polynomials to verify, using λ=−3/2 or −7/2). Thus after degree 64 the absolute series tail on [−1,1] is at most 32 times the absolute degree-64 coefficient. This controls the complete non-polynomial remainder, not sampled convergence.

Set a=2u²−1, u∈[0,1], to flatten the outer half-power. Exact directed dyadic integration on 1024 closed u cells yields (9J₅−J₃)/(2√2π) with numerator interval [−570442861538595707552617745,−375034122519510596790173826] over 2^96, strictly negative. The replay below uses lower/upper integer rounding and integer square-root envelopes. Thus A₀<0 for all sufficiently small positive c. At c=1/2 the [exact equilateral N4 analytic constant](EQUILATERAL_N4_ACTUAL_RESTORED_BRANCH.md) is positive; IVT gives an actual root in (0,1/2), separate from the certified root near .9015. All these interior shapes retain strict pairwise no-antipodal and convex-hull margins at any fixed positive c. For each sufficiently small nonzero midpoint skew, the same two-root existence follows by preserving the strict signs at fixed interior c endpoints and at an equilateral-near middle point; no global topology or number of roots is inferred.

## Exact directed replay


Run `node check_n4_open_antipodal_second_zero.cjs` for the independently replayed exact boundary sign. The existence proof concerns an actual interior zero and does not assert the sign of the next coefficient there.
