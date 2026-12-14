# Check of the abelian cycle and its direct ghost image

The density, scalar and ghost ideal in the
[tadpole calculation](../../explore/physics/3d-induced-level/tadpole.md)
pass the following checks. They concern the direct order operator.
The higher pages on classical cycles are a separate question.

## Original determinant

Use lexicographic edges
$A_1,A_{n+1},A_2,B_1,\ldots,A_n,B_{n-1},B_n$ with the two outer
links directed from vertex zero. This moves $A_{n+1}$ through
$2n-2$ positions and leaves the sign unchanged. Fix source one
and use the potential $\Phi$ and residual $X$ of the linked calculation.
Writing the real and mean forms on the $n-1$ interior triangles,
the paired coefficients are
$D_i=X_i\Phi_{i-1}-X_{i-1}\Phi_i$. Indeed the terms containing
$Z_0$ cancel since their components are multiples of the mean
row. The last paired coefficient is
$D_0=X_1(\Phi_0-\Phi_n)-X_n(\Phi_0-\Phi_1)$. The two last
logarithmic columns can be put first at no sign cost.
The interlacing sign $(-1)^{\binom n2}$ cancels the sign
$(-1)^{n/2}$ from the ordered heat extraction before averaging.

More explicitly, start from the grounded incidence rows. Append
the time columns with entries $-(\Phi_i-\Phi_j)/t_e$ and
$-(Z_i-Z_j)/t_e$ in their own column for each edge $i\to j$,
with the common real factor $1/2$ left outside. Interleave the
coordinates at each vertex and the directions at each edge.
The [replay](2026-12-13-abelian-tadpole.py) checks that the determinant after
deleting time column $e$, numbered from zero, is
$$
 (-1)^e t_e\,D_0\prod_{i=2}^nD_i\,/\,\prod_jt_j .
$$
It also forms the coefficient matrix of all $D_i$ as linear
functions of $Z$ and contracts directly against $L^{-1}/2$.
Off the diagonal the result is $-c w_iw_j$ with
$$
 c=\frac{\Phi_0^2 H_{1n}}{2A_1A_{n+1}},\qquad
 w_i=A_i\ (2\le i\le n),\qquad w_0=A_1A_{n+1}/\Phi_0 .
$$
Thus every matching gives the same signed contribution, and
the two negative signs per matched pair in the cycle normalization
cancel. For $n=2h$ the scalar after removing $(n-1)!!U^{-3/2}$ is
$$
 c^h\frac{\prod_i w_i}{\prod_j t_j}
 =\frac{(F\prod_i B_i)^{h-1}}{2^h U^{n-1}}.
$$
The [receipt](2026-12-13-abelian-tadpole.json) records three tests at each
even order through twenty, including every pair covariance.

## Scalar check without telescoping

Let $\mu=(n+1)/2$ and use the fixed endpoint $e$ at distance one
from the root in dimension $n+3$. In resistance variables the
ordinary position Gaussian integral over the other $n$ vertices
with measure $d^{n+3}x_i/\pi^{(n+3)/2}$ gives
$(F/\prod_j t_j)^{-(n+3)/2}e^{-U/F}$.
Multiplying by the Schwinger measures gives $F^{-(n+3)/2}$
times $\prod B_i^{h-1}$ and the exponential.
Separating the common resistance scale gives the gamma factor
$\Gamma(n+1/2)$, with the power $(F/U)^{n+1/2}$.
The net exponent of $F$ is exactly $h-1$.

In the radial Fourier integral, paired denominators are
$(\ell+1/2+i\xi)_{n+1}$ and its conjugate, with the subscript
denoting a rising factorial. The beta integral and Parseval
give $\binom{2n}n/(2\ell+1)_{2n+1}$ after stripping the common
numerator. With the spherical multiplicity of the source proof,
the remaining sum is
$$
 \frac{1}{2^{2n}(n+1)!}
 \sum_{\ell\ge0}\frac{\ell+\mu}{(\ell+1/2)_{n+1}} .
$$
All terms are positive. Integrate the rising factorial by beta
and sum the ordinary geometric series and its derivative.
The sum without the displayed prefactor is
$$
 \frac{\mathrm B(3/2,n-1)+\mu\,\mathrm B(1/2,n)}{n!}
  =\frac{n}{2(n-1)(1/2)_n}.
$$
This gives the same factor
$2^{n-1}n\binom{n}{h}/((n-1)(2n)!)$ after dividing by $\pi^h$.

## Signs and image

Removing each contracted odd letter in lexicographic edge order
costs $3n$ or $4n-2$ inversions. In the first orientation each
path pair costs one, and the remaining ghost at vertex zero
contributes $2n$ crossings. In the opposite orientation the early
last-vertex matter letter has $2n-1$ inversions, with $2n-1$
more from the last ghost after that letter is removed. Thus both
signs are positive, in agreement with the other edge order.
For $B^n$ the $n!$ labelled assignments remain after cancellation
of reflection. Root ghost spectators are never consumed.

For the fan, after extracting the common $(ab)^h$, the alternating
degree-$d$ polynomials have dimension $\lfloor(d+1)/2\rfloor$ by
pairing monomials under exchange. The listed odd derivative orders
give distinct exact powers of $a+b$ by setting $a=-b=1$ in the
remaining factors. Positivity follows from the strict maximum at
the source in the grounded Green column, using symmetry to exchange
the point and source in its off-diagonal entry. Hence the selected
fan inputs indeed span all claimed pairs. The single-ghost image
uses the charge sum and total differentiation, establishing the
stated ideal including the case of cancellation of that sum.

~~~sh
python3 -B 2026-12-13-abelian-tadpole.py | cmp - 2026-12-13-abelian-tadpole.json
~~~
