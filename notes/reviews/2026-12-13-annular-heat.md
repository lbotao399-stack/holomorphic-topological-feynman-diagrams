# Independent normalization check for the marked D3 annulus

I checked [the equivariant annulus](../../explore/twisted-holography-N4/annular-ward/README.md)
and [the local cut](../../explore/twisted-holography-N4/annular-ward/contact.md)
against the pinned field pairing and heat operator. The two-ghost
coefficient agrees including the sign. The calculation below uses a
different normal seam family and permits unequal cutoffs at the
three tangent edges.

## Normal heat and character

On a complex plane let $y$ be a unitary eigenvalue of the pullback
of a linear normal transformation, with $y\ne1$. Integrating its
scalar heat kernel along the graph gives $1/|1-y|^2$ by a real
change of variables. The two antiholomorphic form degrees have
supertrace $1-\bar y$. The result is $1/(1-y)$ at every time.
This fixes the local coefficient of the Cauchy diagonal for the
normal trace, with complex orientation. The calculation is a
convergent graph integral, without a global trace-class assumption.
On three normal planes multiply these factors. In the presence of
the holomorphic Koszul differential the commutator with the normal
Dolbeault adjoint lowers normal antiholomorphic degree. It cannot
affect the trace, since all other insertions preserve that degree
or lower it further.

Use eigenvalues $y_\ell=r_\ell^{-1}$ and the two fiber supertraces
$\prod_\ell (1-y_\ell)$ and $\prod_\ell (1-r_\ell)$. Thus the normal
answer for this rotation is $\prod_\ell (1-r_\ell)$. This equals the
Euler trace of the exterior algebra of the three contractions, one
of the checks on the resolved diagonal. I independently used
$\xi=\exp(2\pi\mathrm i/21)$ and
$$
 r_1=\xi^{1+3j},\qquad r_2=\xi^{1+3k},\qquad
 r_3=\xi^{-2-3j-3k},\qquad 0\le j,k<7.
$$
Every eigenvalue differs from one. Averaging the seam with coefficient
$r_i^{-1}-r_i$ acts as $+1$ on $\theta_i$, as $-1$ on the complementary
exterior pair, and as zero on the other six basis states. The
supertrace is $-2$. The [replay](2026-12-13-annular-heat.py) performs
all the cyclotomic reductions, including the nonzero denominators.

For a marked $\operatorname{Tr}(\gamma^i\beta_i)$ the
[inverse pairing](../../sources/LLC_main.tex#L1564) puts the same
minus sign on both orders of this pair. An unordered self-contraction
therefore has weight $-\tau$ for a color trace with fundamental
normalization $\tau=1/2$. The two selected normal degrees have
opposite supertrace signs, explaining the factor $\tau/2$ multiplying
the matrix with entries $+1,-1$. No tangent scalar has been used
to choose this normalization.

## Tangent plane waves and the sign

Use $A=\mathrm i g c$ and the odd adjoint action $B=\operatorname{ad}_A$.
For the first jets of $B$ the tangent heat perturbation is
$J=-2\sum_a\iota_a\partial_a B$, with $\iota_a$ the contraction on
antiholomorphic forms and $\partial_a$ the holomorphic coordinate
derivative. Moving an odd coefficient through a contraction gives
a minus sign. The two contractions in order $1,2$ give another
minus on $d\bar z_1 d\bar z_2$. The ordinary matrix trace is cyclic
with the signs of the external parameters. Thus $J^2$ removes the
relative antiholomorphic volume with coefficient
$8\operatorname{Tr}(\partial_1B\,\partial_2B)$. This evaluates the
tangent kernel **coefficient at the mark**. An ordinary operator
supertrace on all tangent forms would annihilate a degree-lowering
endomorphism.

By the [pinned heat kernel](../../sources/LLC_main.tex#L1578), the
remaining scalar is $-1/(32\pi^2 T^2)$. Multiplication by $T^2/2$
from the two time-ordered perturbations gives
$-\operatorname{Tr}(\partial_1 B\,\partial_2B)/(8\pi^2)$. This
minus is consistent with the Euclidean orientation
$\Omega\,d\bar z_1 d\bar z_2=-8\,d^4x_E$. The complex orientation
has the opposite sign.

To compare with [the ordered Wick operation](../../sources/LLC_main.tex#L1799),
use two independent odd parameters $\eta,\rho$ and
$$
  B(z)=\eta M e^{p\cdot z}+\rho L e^{q\cdot z}.
$$
The matrices $M,L$ are even. The three displacements at the mark
are $x-y,x,y$ with times $t_1,t_2,t_3$, and $T=\sum_j t_j$.
On the heat edge set its differential equal to zero inside the
other two one-forms after extracting the exterior volume of that
edge. The remaining wedge coefficient multiplying
$\bar x_1\bar y_2-\bar x_2\bar y_1$ in the ordered volume is
$+1,-1,+1$ at the three cuts. The three cut signs cancel these.
They already account for the interchange of the first two labels
relative to times in the heat composition ordered from the mark
back to the mark.

In each complex coordinate the precision matrix is
$$
 H=\begin{pmatrix}
 t_1^{-1}+t_2^{-1}&-t_1^{-1}\\
 -t_1^{-1}&t_1^{-1}+t_3^{-1}
 \end{pmatrix},\qquad
 h=\det H=\frac{T}{t_1t_2t_3}.
$$
The normalized expectation of the antiholomorphic determinant against
the two holomorphic exponentials, in the indicated order, is
$$
 \det\left(2H^{-1}\begin{pmatrix}p_1&p_2\\q_1&q_2\end{pmatrix}\right)
 =\frac4h(p_1q_2-p_2q_1).
$$
This follows by introducing two antiholomorphic sources and
differentiating the exponential of the mixed covariance. The pure
holomorphic covariance is zero. Exchanging the waves changes the
determinant sign and also exchanges $\eta,\rho$. Hence the coefficient
is $8/h$ times $\operatorname{Tr}(\partial_1B\,\partial_2B)$.
The exponentials generate every holomorphic jet.

For the ordered odd letters
$B(x),\beta_x,B(y),\beta_y,\beta_0$ with zero-based indices, the
two derivative-removal orders are $(4,1,3)$ and $(3,4,1)$. Appending
the remaining indices $(0,2)$ makes each an odd permutation. The
three negative matter pairings make each overall sign positive.
The two choices cancel the vertex factorial. This verifies the
additional sign between the unordered normal self-contraction
$-\tau$ and the actual vertex tensor $+\tau$ in ordered form.

Remove $\tau\operatorname{Tr}(\partial_1B\,\partial_2B)$.
The signed density at cut $j$ is exactly
$$
 \frac{-64}{(32\pi^2)^3}\frac{t_j}{(t_1t_2t_3)^3}
 \frac{(2\pi)^4}{h^2}\frac{8}{h}
 =-\frac{t_j}{4\pi^2 T^3}.
$$

## Unequal cutoff test

Cut at $t_j=a_j>0$ and integrate each remaining $t_k,t_l$
between its own lower and upper times $a_k,b_k$ and $a_l,b_l$.
An exact primitive in both free times is $-a_j/(8\pi^2 T)$.
Consequently the normalized integral from this face is
$$
 -\frac{a_j}{8\pi^2}
 \left(
 \frac1{\sum a_i}
 -\frac1{a_j+b_k+a_l}
 -\frac1{a_j+a_k+b_l}
 +\frac1{a_j+b_k+b_l}
 \right).
$$
For fixed positive upper times and all lower times tending to zero,
the sum of first terms is exactly $-1/(8\pi^2)$ and the rest tend
to zero. This proof permits arbitrary ratios of the lower times.
It verifies the entire heat coefficient without a multiplicity
assumption about the three faces.

Finally the trace of the two adjoint actions on the matrix space is
$2N\operatorname{Tr}(XY)-2\operatorname{Tr}X\operatorname{Tr}Y$ by
the two left and two right multiplication terms. On traceless waves
only the first term survives. From the
[spinor conventions](../../sources/LLC_main.tex#L143) there is a
factor of eight between the raised contraction of the ghost
derivatives and their ordered first-jet trace. The coefficient of the
raised fundamental trace is therefore
$$
 -\frac{\tau}{8\pi^2}(2N)(\mathrm i g)^2\frac18
   =\frac{g^2N}{64\pi^2}.
$$

This checks the prescribed local equivariant annulus, including its
comparison to the heat-regulated brane contact. It neither determines
a one-handle term nor constructs a gravitational Ward differential on
general interacting observables. The nonclosed matter mark and its
specified source scheme are essential.

[Exact receipt](2026-12-13-annular-heat.json)

~~~sh
python -B 2026-12-13-annular-heat.py | cmp - 2026-12-13-annular-heat.json
~~~
