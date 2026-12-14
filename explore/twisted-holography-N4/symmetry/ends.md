# The one-loop differential on general point products

The [length theorem](quantum.md) identifies the first positive-genus
term at pure D3 flux. Here we determine the **whole genus-one
operation**, allowing arbitrarily many letters, all their
holomorphic derivatives and every minimal descendant. In the
two-hit part the two marked ends have *independent* odd arguments.
This is needed to distinguish vector, bivector and higher
polyvector products that the common odd shift cannot separate.

For each unordered pair of primary ranks from zero through four,
the minimum-length two-hit operation on closed regular lifts
at nonzero flux has a nonzero normal Dolbeault value **unless
both ranks are zero**. No derivatives on the two marked letters
are needed. The exception vanishes identically at that length.
This is a statement about the operation, with the meaning of
closed inputs as in the [classical extension](extension.md).

## 1. Fixed normalization and the one-hit term

Use the [flat local solution](../../iib-bcov/operator/fusion-general/induction.md)
on the complement and its original holomorphic jet coordinates.
Use the positive classical descendant convention, with even
superfields $A_i$ of level $i$ and polyvector rank at most $4-i$.
Distinct odd factors can be evenized by independent odd coefficients.
Take the solution with zero constant term in fields of
$$
 U=T(U),\qquad T(s)=\sum_{i=0}^4 A_i s^i/i!,\qquad
 H=(1-T'(U))^{-1}.
$$
In this note $U$ denotes the **classical vertex**, and we write
$U_{\rm ang}$ for the normalized normal angular form of
[the flux calculation](quantum.md). With tangent directions
$v_1,v_2$ replace $A_0$ by the fluctuation plus
$N v_1v_2 U_{\rm ang}$. In all the formulas make this replacement
*after* forming the operation, including on jets. It is enough
to retain terms of degree zero and one in this background by the
exterior degree bound. Untouched factors at the point are
fluctuations.

Remove the common genus factor $-\lambda^2/(2\pi i)^5$.
With $M_{ij}=\partial_i\partial_j U$ and $C^{ij}$ its cofactor,
the one-hit rule on $A_0$ is
$$
 -\partial_\Omega\left(\frac{H}{24}
   \left[H T''(U)\det M+
            \partial_i\partial_j((\log H)C^{ij})\right]\right),
 \qquad
 \partial_\Omega=\sum_i\partial_i\partial_{\theta_i}.
$$
Here $\theta_i$ are the five odd coordinates of a polyvector,
and the repeated cofactor indices are summed. This follows by
varying $\int\mathrm{Tr}((\log H)\det M)/24$,
using $\delta U=H\delta A_0$ and integrating by parts twice.
This is the [genus-one action](../../iib-bcov/operator/README.md#direct-all-arity-genus-one-master-equation-on-the-fivefold).
Apply total derivatives for jets. Positive-level letters have
no genus-one variation by themselves, since only the primary
propagates. The one-hit part extends by the graded product rule.
At zero descendant inputs this entire part vanishes.

## 2. The two-hit kernel

It remains to use the marked hexagon, whose five other vertices
carry $U$ by two primary variations of the classical action.
These exhaust the possibilities by
[graph degree](../../iib-bcov/operator/README.md#graph-degree).
Expand any input polynomial by its graded second derivative
on primary jets, keeping the other factors untouched.
The following kernel is contracted with that ordered Hessian.
The factor $1/2$ in the kernel accounts for reflection. For
two separately labeled factors both orders occur. A pair of
identical scalar factors in $\phi^2/2$ has unit Hessian.

Use five labeled Fourier waves in $U$. At fixed order around
the cycle let $p_j$ be the wave covector at site $j$, $1\le j\le5$,
and $D=\det(p_1,\ldots,p_5)$ in the coordinate volume. Write
$t_e$ for the six edge lengths of sum one in order from the
left marked end to the right, starting at zero. Set
$$
 T_i=\sum_{e=i}^5t_e,\qquad
 y_e=\sum_{i\le e}p_i-\sum_{i=1}^5T_i p_i,\qquad
 G_{ji}=T_{\max(i,j)}-T_iT_j.
$$
Here $T_i$ denotes a tail, distinct from the generating
polynomial $T(s)$. The two odd endpoint coordinates $L,R$
are five-component covectors. For $D\ne0$ write
$R-L=\sum_i d_i p_i$, so each $d_i$ is odd. Introduce one
additional odd generator $\sigma$. At site $j$ substitute
$$
 \boxed{\displaystyle
 \theta_j=L+\sum_{i<j}d_i p_i+
 d_j\left(\sum_i T_i p_i-\sum_{i<j}p_i\right)
                    -\sigma\sum_i G_{ji}p_i .}                       \tag{1}
$$
Evaluate the ordered exterior word of all five waves under (1).
The word is in **label** order with the original exterior signs,
regardless of their cyclic placement. For endpoint index sets
$I,J$ extract the coefficient of $L^I R^J\sigma$ in that order,
using increasing order within each set. Denote this scalar by
$B_{IJ}$. This defines the tensor with the external odd factors
stripped, before restoring their graded coefficients.

For holomorphic derivatives with multi-indices $\alpha,\beta$
on the left and right, the tensor is
$$
 -\frac12\sum_{\text{orders}}D^2\int_{1>T_1>\cdots>T_5>0}
           (-y_0)^\alpha y_5^\beta B_{IJ}\,d^5T .                    \tag{2}
$$
The jet factors are the currents entering the point. Their
sum at first order is $\sum_j p_j$, as required by total
differentiation. The integral of a monomial with powers $a_i$
is exactly
$$
               \prod_{j=1}^5\frac1{6-j+\sum_{i=j}^5a_i}.
$$
Thus (2) is a finite rule for all jets. Polarization of each
occurrence of $U$ includes waves made of several fields. Each
such covector is the sum within that group. Use the ordinary
Taylor factorials to pass from the polarized kernel back to
unlabeled copies. At $D=0$ the ordered term vanishes, even
when the right side of (1) has no prescribed value.

### Proof of (1) and (2)

At edge $e$ put $\theta_0=L,\theta_6=R$ and take the product of
the five entries of
$$
 E_e=\theta_e-\theta_{e+1}+\tau_e y_e
$$
with a new odd variable $\tau_e$. Extracting the six $\tau$'s
on the left gives the six original contracted volumes.
The other four entries at each preceding edge have even
total parity, so there is no edge sign left over. The column
order for the determinant is the six $\tau$'s, the selected
$L,R$ variables, then the 25 internal variables in vertex order.
The row order is the thirty edge entries and then the external
word. Hence exactly $1+|I|+|J|$ odd factors are needed in it.

Complete the thirty rows by the selected endpoint generators
and $\sigma=\sum_e\tau_e$. On the common kernel of the edge rows
the equations are
$$
 \tau_e=t_e\sigma+\xi_e,\qquad
 (\xi_0,\ldots,\xi_5)=(-d_1,d_1-d_2,\ldots,d_4-d_5,d_5).
$$
Indeed the tails of $\xi$ are the $d_i$ and its sum is zero.
The constraint $\sum_e\tau_e y_e=R-L$ gives these relations
uniquely. Substitution into $\theta_j=L+\sum_{e<j}\tau_e y_e$
gives (1).

The determinant of the completed rows is $D$. To see the sign,
replace the final edge block by the sum of the six blocks.
Eliminate its boundary terms and use the final row to subtract
$y_5$ from the first five current columns. Order columns as the
25 internal ones, the first five $\tau$'s, the endpoint variables
and $\tau_5$. The permutation has even sign since its inversion
count is $25(6+|I|+|J|)+|I|+|J|$. The first diagonal block has
determinant $-1$ and the next is the determinant of the five
columns $y_e-y_5$ for $e<5$, equal to $-D$. The two remaining
blocks have unit determinant. Thus replacing the last rows by
the exterior word gives $D B_{IJ}$, a polynomial even when $D$
degenerates. The independent heat factor is $-D$ by the
[ordered hexagon calculation](../../iib-bcov/operator/README.md#the-local-operator-phi22).
This proves (2), including the zero rule. In particular no
extension of a rational expression across a rank defect needs
to be chosen.

## 3. All fourteen nonzero rank pairs

Use zero-based direction indices in this section, in order
$x_1,x_2,w_1,w_2,w_3$. The [table](ends.json) lists endpoint
sets and four exterior monomials in order, represented by
lists of their indices. Always take the flux in the last label,
with bivector $v_1v_2$. Multiply the first four monomials by
these functions and take their primary closed lifts.

* For label $i=0,1$ take $\exp(x_{i+1})$. If the monomial does
  not contain the other tangent direction, also multiply by
  $\exp(w_3)-1$.
* For labels 2 and 3 take $\exp(w_1)-1$ and $\exp(w_2)-1$,
  respectively.

No monomial contains its own coordinate index. Those using
the extra factor in $w_3$ also omit index 4. Thus the inputs
are divergence-free and have positive degree in the normal
coordinates and tangent odd variables together. The
[closed lift](extension.md#explicit-lift) applies degree by
degree. Its corrections have positive barred degree and do not
affect the two-form value with one flux present. At the minimum
length four the flux is necessary and there are no descendants.

Set the tangent coordinates to zero and pair the normal class
with $\exp(w_3)$, using residue one for $U_{\rm ang}$. On
the exponential terms the flux momentum is exactly the
negative of the sum of all other **normal** momenta and the
test covector $dw_3$, by integration by parts. A constant
normal label 2 or 3 kills the heat determinant and may be
omitted. The subtractions at labels 0 and 1 must be retained.
The use of exponentials is finite here. Every term has eleven
holomorphic derivatives, including those on the flux. Pairing
against the test at the origin therefore uses only Taylor
polynomials through degree eleven, including the test itself.

The two endpoints are genuinely needed. For instance, two sets
of size four always overlap in five directions. Identifying
the odd arguments kills their monomial, while the last entry
below is nonzero.

The resulting values of (2) for one ordered assignment of the
marked factors are as follows. Restore $-N\lambda^2/(2\pi i)^5$
and the ordered Hessian for the actual operation.

| Left rank | Right rank 1 | 2 | 3 | 4 |
|---:|---:|---:|---:|---:|
| 0 | $1/24$ | $-1/72$ | $-1/360$ | $109/40320$ |
| 1 | $1/36$ | $1/480$ | $11/4032$ | $1/960$ |
| 2 | | $-29/20160$ | $13/20160$ | $1/1440$ |
| 3 | | | $-1/720$ | $11/20160$ |
| 4 | | | | $1/1728$ |

Interchanging the two marked arguments gives the graded sign
$(-1)^{|I||J|}$, checked on each row. Thus the two Hessian
orders add on the graded product. At ranks zero and zero the
flux alone already has rank two while the required total is
one. That pair is identically zero at length four. This
exhausts the minimal primary rank pairs. Nonzero normal
values of cochains do not imply survival of a particular
product in quantum cohomology.

Run [the exact calculation](ends.py) here with python-flint.
The [independent check](../../../notes/reviews/2026-12-14-odd-ends.md)
works directly with the edge rows. An [independent cubature](../../../notes/reviews/2026-12-14-odd-cubature.md) integrates the entire rank table using 372,960 interval determinants.

~~~sh
python3 -B ends.py | cmp - ends.json
~~~
