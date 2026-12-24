# Exact finite-weight corner Q matrices for physical K5 mode zero

Canonical real fixed K5 label 2244343341. Physical pair assignment
is F_xy F_xu G_yu with site powers x=(3,1), y=(3,2), u=(1,4).
This is a certified finite-dimensional projected outer contraction
once directed two-dimensional site moments and pair box endpoints
are supplied. It does not assert a new numerical whole-period bound
or an evaluated challenging compact complement. It supplies an
explicit moderate-rank alternative to integrating each shifted
rational node separately through six outer variables.

## Positive shifted endpoint representation and its interpolation

For a projected pair set
 U=p_i·p_j, V=R_i R_j,
 a=(1-U-V)/2=1-A-B, c=(1-U+V)/2=1-A+B.
For 0<=lambda<=1 its shifted ordinary pair kernel is
\[
 W_\lambda(a,c)
  =\frac{2}{(\sqrt{1-\lambda+\lambda a}
                     +\sqrt{1-\lambda+\lambda c})^2}.
\]
This is exactly V(lambda) in the prior Stieltjes proof since
the denominator after expanding the square is twice
1-lambda A+sqrt[(1-lambda(A+B))(1-lambda(A-B))].
It is half the angular expectation of the reciprocal affine
denominator 1-lambda+lambda[(1-t²)a+t²c], t=sin(theta/2)
with the accepted S³ angle law. Thus it is jointly convex,
nonnegative, decreasing separately, including where a=0 and c>0
by continuity. This representation holds on an entire positive
rectangle, including upper/lower rectangle points not lying on
a physical site pair. It does not pass through an indefinite
Lorentz denominator.

Take a certified rectangle [a0,a1]×[c0,c1] for one pair of
site cells. Its positive bilinear corner interpolation is a
pointwise upper, by first applying the one-dimensional secant
inequality in one coordinate and then in the other. Degenerate
side widths are constants or a single secant. Its midpoint convex
tangent is a pointwise lower whenever chosen nonnegative on the
four corners (check by directed arithmetic; affine => everywhere).
Otherwise use the constant W_lambda(a1,c1), also a positive lower.
The lower should be chosen once per rectangle (not pointwise
max) if retaining the exact low-rank contraction. Both operators
are linear in the underlying kernel values/gradient, so all
69 positive shifted Stieltjes nodes can first be combined before
computing the four interpolation values and the midpoint
gradient. For the physical y-u half edge use its separately
proved rational upper and lower as the two input mixtures;
the upper's positive supplemented ordinary and constant terms
are respectively lambda=1 and lambda=0 (V(0)=1/2).
Ordinary x-y and x-u simply use lambda=1 with no rational error.

The claim that shared node weights can be combined is exact
rather than an estimate of angle averaging. When one kernel
bound is an upper physical surrogate and another a lower
physical surrogate, the rational difference is charged
separately from the rectangle interpolation widths.

## Uniform finite spatial widths

Assume a0,c0>0, put e_a=(a1-a0)/a0, e_c=(c1-c0)/c0 and
kappa=max(1+e_a,1+e_c). Let W_max and W_min be the
opposite corner values. Uniformly in lambda,
W_max/W_min<=kappa. Indeed increasing both shifted positive
arguments by at most kappa scales the squared sum of roots
by at most kappa. This ratio also holds for positive mixtures.
With a_lambda=1-lambda+lambda a and d=sqrt(a_lambda)+sqrt(c_lambda),
\[
 W_{aa}/W=\frac{\lambda^2}{2a_\lambda^{3/2}d}
          +\frac{3\lambda^2}{2a_\lambda d^2}\le2/a^2,
 \qquad
 |W_{ac}|/W=\frac{3\lambda^2}{2\sqrt{a_\lambda c_\lambda}\,d^2}
     \le3/(8ac),
\]
and similarly for c. Thus one-variable secant error and midpoint
Taylor respectively give
  (upper-W)/W <= kappa (e_a²+e_c²)/4,
  (W-tangent)/W <= kappa[(e_a²+e_c²)/4+(3/32)e_a e_c].
The same bounds hold for mixtures by positivity. The usual
secant error is h² sup|f''|/8, whereas Taylor uses increments
at most h/2 in each direction. The tangent is certainly
nonnegative if (e_a+e_c)/2<=1: the logarithmic derivative
absolute bounds are 1/a and 1/c. At e_a=e_c=1/20 this gives
a per-edge upper-minus-lower relative width <.002872,
irrespective of the number of positive rational nodes.

When a0=0<c0 use the finite square-root contrast and constant
lower. In fact the better relative rectangle contrast bound is
\[
 \frac{W_{\max}}{W_{\min}}
 \le\left(\frac{\sqrt{a_1}+\sqrt{c_1}}
                 {\sqrt{a_0}+\sqrt{c_0}}\right)^2.
\]
The ratio decreases under a common positive shift of the two
arguments: derivative of log(sqrt(x+z)+sqrt(y+z))
is 1/(2sqrt((x+z)(y+z))). This proves the displayed bound
for all lambda (lambda=0 trivial). It keeps actual coincidence
cells finite without pretending the error there is quadratic.
A known compact positive lower height makes c0>0; no ideal
rim with c0=a0=0 should be sent to this rectangle routine.
Use the independent physical rim bound for that part.

## Exact finite geometric Q matrices

For any rectangle bilinear polynomial
 A00+A10*a+A01*c+A11*a*c
its exact pair expansion is
 alpha0 + alpha1 U + alpha2 V + (A11/4) U² -(A11/4) V²,
where
 alpha0=A00+(A10+A01)/2+A11/4,
 alpha1=-(A10+A01)/2-A11/2,
 alpha2=(-A10+A01)/2.
In particular the pair coefficient matrix is diagonal in
the eight site features
  z=(1,x,y,R,x²,xy,y²,R²).
This follows by expanding U²=x_i²x_j²+2(x_i y_i)(x_j y_j)
+y_i²y_j². The tangent lower is the same formula with A11=0.
One may reduce to seven linearly independent features using
x²+y²+R²=1; keeping eight preserves diagonal pair matrices.
Coefficient signs need not be positive, even though each
upper/lower pair polynomial is pointwise nonnegative.
Directed rational or signed interval arithmetic is required.

For each site cell let M_i=int z_i z_i^T dmu_i with its true
physical site weight (including justified signed moment
enclosures). Only moments through degree four are needed
(at most 35 monomials in three coordinates, before sphere identities).
The integral on a product of three cells is exactly
\[
 \operatorname{tr}(M_x Q_{xy} M_y Q_{yu} M_u Q_{xu}^{\,T}).
\]
This keeps all shared-site geometric correlations; it does
not multiply independent pair averages or assume pair
independence. It is the correct y-u half-edge matrix.
The same formula with block-diagonal site M's and sparse
eight-diagonal pair blocks Q sums any Cartesian product of
site banks. The common physical factor 8 pi sqrt(pi) is
included once, using the projected probability measure.
An arbitrary archive x-y mask is not automatically a Cartesian
product bank; use explicit signed offset cell selection or an
independently nonoverlapping decomposition to replace it.

Thus a bank with B_i site cells stores at most 8 B_i B_j
geometry coefficients per pair and 2D normalizations/moments,
instead of 69 shifted evaluations per outer triple and angular
samples. Four kernel corner values and the center gradient
are enough for each pair block; cache repeated rational
corner data if available. Relative product widths can be
budgeted with positive block mass and
product(1+epsilon_e)-product(1-epsilon_e), keeping the
already certified 69-shift half-width separately. Coarse
near-diagonal blocks and exact signed moment width may still
dominate, so the .05 relative-coordinate example is an
explicit finite engineering criterion, not a claim that
the current whole archive meets it cheaply. No numerical
whole-period endpoint or new overlap accounting is inferred.
