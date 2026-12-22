# Independent audit: native two-switch ratio to physical simple peak

This is the fixed-source positive linked ratio only. For any fixed
finite λ>0 the exact positive Poisson density is ρ=(1-X)^2 q(X).
The Bernstein coefficient estimates and factorial weight make
q and its first ordinary derivatives continuous on [0,1]; q(0),q(1)>0
by the native j=0 contribution alone. Δ≥13λ²/200>0 by mode j=1.
No step below is valid with the signed carrier replacing this density.

## Native sign and endpoints

Let y=−log X, m(y)=Xρ(X) for y>0, extended by zero for y≤0;
F(y)=∫_{−∞}^y m(v)dv. Then m(y)~q(1)y² as y↓0 (X→1),
and m(y)~q(0)e^-y as y→∞ (X→0). The latter limit is mass
integrable, and q regularity yields the corresponding logarithmic
slopes +2/y+O(1) and −1+o(1). Q=m/(Δ+F) is continuous and
positive on y>0, tending to zero at both endpoints.

Write B=(1-X)q>0, V=(1−3X)q+X(1-X)q', h=m'/m=−V/B.
For C=V'B−VB', h'=X C/B², prime on h in the y coordinate.
If V endpoints are strictly opposite (positive at X=0), and
C<0 wherever V≤0 in the open X interval, each V zero has V'<0.
Thus exactly one X* exists, 0<X*<1. For 0<y<−log X*, h>0 and
h'<0. Let z=h−Q; Q'=Qz and
 (exp(∫_{y0}^y Q) z)' = exp(∫_{y0}^y Q) h'.
This is strictly negative on that branch. Near y=0,
z~2/y>0 by Δ>0, and at y=−log X* one has z=−Q<0. There is
one simple downward z zero. For larger y, h<0, so Q'<0.
Therefore Q has a simple maximum, and each 0<c<max Q gives
the ordered sign pattern −,+,− for
  S_c=m−c(Δ+F),
with exactly two finite switches, and negative constant limiting
values at the extreme y endpoints. S_c itself is bounded,
not integrable on the whole line; the convolution still is.

## Physical convolution and its strictly confluent kernel

Let t=log p, K(r)=g_scalar(exp r)=E[e^r T exp(−e^r T)].
Its integral in r is 1 by y=e^rT. Its CDF is A(exp r);
indeed derivative in r gives K and the lower CDF boundary is zero.
Then, by Tonelli and the fixed-source native definitions,
 H(e^t)=Δ+∫ m(y) A(e^(t−y))dy = (K*(Δ+F))(t),
 G(e^t)=(K*m)(t).
The constant Δ genuinely survives convolution unchanged (∫K=1).
Consequently physical Ξ−c has numerator K*S_c.

For an independent total-positivity argument, write T=A_g/B_g
with independent Gamma(3/2,1) and Gamma(1/2,1) variables. If
E~Gamma(1,1) is independent, K is the density of
log(E/T)=log E−log A_g+log B_g. Each log-Gamma density is
 k_α(r)=e^(αr−e^r)/Γ(α), α>0.
The ordered translation matrix k_α(t_i−y_j) factors positive
row/column weights times exp(a_i b_j), a_i=e^t_i increasing,
b_j=−e^-y_j increasing. The exponential kernel is strictly
totally positive, including rows repeated with successive
derivatives: the ordinary exponential Vandermonde and its
confluent determinants are positive (equivalently the ordered
exponentials form an extended complete Chebyshev system, with
Wronskian exp(a Σb_j)∏_{i<j}(b_j−b_i)>0).
The chain from a to t and row weights is triangular with positive
diagonal for successive derivative rows. Reflection merely
transposes the translation kernel; the same exponential argument
also applies to confluent columns, hence to t-rows after reflection.
The continuous Cauchy–Binet composition of the three kernels gives
strict confluent minors of order 1,2,3 (and larger); integrate
over ordered intermediate points, with strictly positive
integrands. Derivative minors are legitimate: every needed
log-Gamma derivative is a polynomial in e^r times k_α(r),
integrable and bounded; dominated integration applies to the
convolutions and derivatives against bounded S_c.

## Direct signed-level proof, including stationary and endpoint issues

Fix c with 0<c<max Q. Let y1<y2 be the two switches of S_c.
If Ξ−c had 3 zero conditions counting multiplicities,
choose the three corresponding ordered t evaluation/derivative
rows of K (e.g. value+first derivative at a stationary root).
All three integrals against S_c vanish because H>0 and smooth.
Form a function of y by the determinant with those rows and
the columns at y1,y2,y. It is a fixed linear combination of
the three row functions, hence has integral zero against S_c.
However strict confluent TP3 shows its sign pattern on intervals
cut by y1,y2 is +,−,+ up to an overall constant, since permuting
the third column across each fixed column flips sign. Its product
with S_c has constant strict sign there and integrates nonzero,
a contradiction. Thus at most two zero conditions are possible.
For c≥max Q the physical Ξ<c strictly: Ξ is the weighted
average of Q with strictly positive kernel and positive Δ+F,
and Q is not constant.

At every finite p, Ξ>0. As p→0, g_scalar(pX)≤(2/√π)√(pX)
and H≥Δ>0, so Ξ→0. As p→∞, g_scalar(pX)→0 for each X>0,
and bounded convergence using finite positive mass and the bound
g_scalar≤1/e gives Ξ→0 while H→Δ+∫ρ>0. A maximum is therefore
attained at an interior point. A degenerate maximum would
give value+first+second derivative zero conditions for that
level; two distinct maxima would also supply ≥3 conditions.
For a stationary point at any submaximal positive level, its
multiplicity is at least two, and the two endpoint limits plus
a strictly higher interior value force a different root,
giving at least three conditions. Thus the unique maximum is
simple and the physical derivative is strictly positive/negative
on the respective sides. All statements for p versus t transfer
because p>0.

The endpoint behavior at X=1 supplies the positive initial native
logarithmic slope, while X=0 supplies the integrable decaying
native profile and causes no boundary atom. A finite
λ∈[10,12] proof would still require its specific native C guard;
this audit does not claim that guard has passed and did not run it.
