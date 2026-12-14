# Independent transverse probe check with all four matrix sources

[Point coupling](../../explore/twisted-holography-N4/annular-handle/perpendicular/README.md) ·
[Independent calculation](2026-12-13-annular-perpendicular.py) ·
[Receipt](2026-12-13-annular-perpendicular.json)

I find the compact pairing, gauge coupling, relative character and ghost
correction consistent for the frozen probe prescription. The following
extension tests all four auxiliary matrix sources at once. In particular
it exhibits the scalar anomaly that must be accounted for if the diagonal
sources are kept.

## Spatial and cyclic signs

In one coordinate let the two compact representatives use independent
smooth radial cutoffs $A,B$ vanishing near zero and equal to one near
infinity. The two products, after taking the Koszul supertrace where
necessary, give the same form
$$
 (1-A)\frac{\bar\partial B}{x}
 +(1-B)\frac{\bar\partial A}{x}
 =\frac{\bar\partial(A+B-AB)}{x}.
$$
The negative contribution in the supertrace of the degree $-1$
basis vector compensates the negative component in the compact
inclusion. Integration with $dx$ by the boundary circle gives
$q=2\pi\mathrm i$ irrespective of the two choices. With a bare
contraction on one side one obtains $q$ from the other cutoff alone.

For the three normal directions grouping each barred form with its
holomorphic coordinate has sign $(-1)^3$. The volume
$2dz_1dz_2$ is already in the physical tangent trace. This gives the
ambient coefficient $-1/(\tau q^3)$, with $\tau=1/2$. For the
mixed arrows, the two odd maps on the tangent side precede the
three odd maps on the normal side, with no crossed odd pair in
the ordered composition $TS$. Now the grouping sign is
$(-1)^{10}$, the tangent orientation gives $-1$ and the volume
factor is $2$. Hence
$$
 -\frac{1}{\tau q^3}(-1)\,2q^5=\frac{2q^2}{\tau}.
$$
An odd auxiliary extraction crosses the spatial degree-three map.
Thus the reverse arrow of the odd block requires its additional
minus sign after this common normalization.

Freezing the auxiliary self-fields here means omitting their
propagators and their field equations. The remaining spatial
weight count uses all five rotations, retaining the volume
character. With constant tags and $r$ mixed pairs, the weight
in normal direction $j$ is $-r-m_j$ where $m_j$ counts normal
contractions. A connected local graph of loop number $\ell$ has
trace weight $\ell-1$ after inverse pairings. For $r\ge1$ this
requires $r=1$, $\ell=0$ and $m_j=0$ for every $j$. The tangent
weights then require constant letters. The mixed degrees already
sum to five, so the $p-3$ homotopies at arity $p$ require $p=3$.
The three cyclic rotations remove the cubic denominator. This
accounts only for local action terms. The contact with the
observable uses the separate one-mark prescription.

## Full source identity

Use $a,d$ for the two odd diagonal source matrices, $m,r$ for
the even off-diagonal sources in the order of the point coupling.
The source matrix is
$$
 X=\begin{pmatrix}a&m\\ r&d\end{pmatrix}.
$$
Keep coefficients on the right of the auxiliary matrix units.
The odd differential on this matrix is $\delta X=X^2$ in the
graded tensor product. On coefficient matrices this gives
$$
 \delta a=a^2+mr,\qquad
 \delta d=d^2+rm,\qquad
 \delta m=am-md,\qquad
 \delta r=dr-ra .
$$
The signs of the two off-diagonal formulas include moving the
differential through an odd matrix unit. Thus $\delta^2=0$ and
$\delta(\operatorname{Tr} a-\operatorname{Tr} d)=0$. In the point
grading $a,d$ have degree one, $m$ degree zero and $r$ degree two.

Write $\epsilon_i$ for the parity of an auxiliary index. Denote the
column variables by $P=(\psi,u)$ and row variables by
$B=(\bar u,\bar\psi)$, of parities $1+\epsilon_i$ and
$\epsilon_i$, respectively. Products $B_j P_i$ contract the physical
color. Define $s_{ij}=(-1)^{(1+\epsilon_i)(1+\epsilon_j)}$.
The cyclic word with the tag between the two arrows gives
$$
 S_X=\sum_{i,j}s_{ij}X_{ij}B_j P_i .
$$
Indeed, moving the first column coefficient past the auxiliary
unit, its coefficient, the reverse arrow and its coefficient gives
even sign. Moving it past $B_j$ is included in this count.
The remaining sign from the dual-basis choice cancels the odd
part of the reverse spatial crossing contributed by the extraction
and the unit together. Finally the tag coefficient crosses the
reverse arrow with exponent
$(1+\epsilon_i+\epsilon_j)(1+\epsilon_j)$, equal modulo two
to $(1+\epsilon_i)(1+\epsilon_j)$.

Let $S=S_{\rm pt}+S_X$ with $S_{\rm pt}=c^A J_A$ in the
[point convention](../../explore/twisted-holography-N4/annular-handle/perpendicular/README.md).
Then on the absolute complex, with the variables in the exponential
taken as formal sources,
$$
 \boxed{(Q+\delta+\Delta)e^S
   =N(\operatorname{Tr}a-\operatorname{Tr}d)e^S.}
$$
To prove this, suppress the physical index in partial derivatives.
The two first derivatives are
$$
 \partial_{P_i} S_X=(-1)^{1+\epsilon_i}\sum_j s_{ij} X_{ij} B_j,\qquad
 \partial_{B_i} S_X=\sum_h(-1)^{\epsilon_i\epsilon_h}s_{hi} X_{hi} P_h.
$$
Their second derivative summed over $i$ and color is
$N(\operatorname{Tr}a-\operatorname{Tr}d)$. For an even action the
remaining term in $e^{-S}\Delta e^S$ acting on one is the sum
of products of the two first derivatives. In the pure source
contribution, the coefficient of
$X_{hi}X_{ij}B_j P_h$ in that sum is
$$
 (-1)^{\epsilon_h}s_{ij}s_{hi}
 = -s_{hj}(-1)^{(\epsilon_h+\epsilon_i)(\epsilon_h+\epsilon_j)}.
$$
The right side is exactly the negative of the coefficient in
$\delta S_X$. The mixed contribution vanishes by color invariance
of $B_jP_i$ under the action generated by $S_{\rm pt}$. The pure
physical contribution cancels $(c^2)^A J_A$ as in the
[gauged operator](../../explore/twisted-holography-N4/finiteN_k2/quantum-brane/README.md).
Every positive-order physical term has a derivative on a physical
letter other than $c$ and hence annihilates this exponential.
This last statement applies to the exponential alone. On its
product with an observable that derivative can hit the observable,
giving precisely the $J_A F^A$ contact.

Equivalently one can subtract multiplication by
$N(\operatorname{Tr}a-\operatorname{Tr}d)$ from the differential
before transporting it by $e^S$. That multiplication squares to
zero and anticommutes with the original differential. This is
the infinitesimal $N$th Berezinian character. Setting all tags
to zero recovers the frozen insertion without the character term.
Keeping only the mass is also consistent, since the other source
variations vanish there. Arbitrary fixed matrices solve no such
automatic background equation. The result therefore concerns the
specified charged probe, without quantizing auxiliary self-fields.

For the original relative conventions take
$\alpha=\bar\psi$, $b=u$, $\beta=\psi$, $c=\bar u$ in
[the endpoint equations](../../explore/twisted-holography-N4/finiteN_k2/determinant-sector/general-flavour-endpoint/recovered_comparison.md).
Here the last $c$ is a row endpoint, distinct from the physical
ghost. The empty meson $\bar\psi_a\psi_d$ is dual to the source
with the transposed indices. Its commutator with $\Delta$ in
the order $[\Delta,\bar\psi_a\psi_d]$ gives
$\psi_d\partial_{u_a}-\bar\psi_a\partial_{\bar u_d}$.
This fixes the relative mass derivative sign. The two diagonal
generators give the two weight-$N$ equations in the order odd
then even block. The remaining lower off-diagonal generator gives
the odd relation.

## Replay

The independent signed polynomial implementation checks the full
source formula for all sixteen pairs of physical and flavor ranks
from one through four. These have 600 ghost and source generators
and 1,800 distinct cubic terms in total. The ordered half of the
mixed first-derivative product has 3,600 terms canceled by its
opposite ordering. For ranks at most two the check also evaluates
$\Delta(S^2)$ directly before using any product rule. A separate
Berezin test integrates a nonsymmetric Vandermonde mass through
six flavors at each of the four ranks, giving
$(\prod_{i=1}^{k-1}i!)^N$. These calculations complement the
4,320 generator tests of the point coupling.

~~~sh
python3 -B 2026-12-13-annular-perpendicular.py | cmp - 2026-12-13-annular-perpendicular.json
~~~
