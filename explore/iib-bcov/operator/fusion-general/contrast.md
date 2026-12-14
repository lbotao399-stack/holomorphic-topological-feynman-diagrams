# A strict inequality for two distinct soft directions

The [maximal symbol](top.md) on five hard momenta has components
that evaluation on a single repeated soft direction cannot detect.
In the worldsheet normalization of the
[fivefold primary vertex](../../README.md#all-genus-primary-vertex-from-the-worldsheet)
the actual primary tensor has a **nonzero component of this kind
at every genus $g\ge4$**. In particular at genus four we determine
the sign of a new linear combination of the three coefficients.
This calculation uses the Betti integral and the
[real soft theorem](../../README.md#generic-rank-and-sharp-simultaneous-soft-limits).
The identification with the quantized fivefold action uses the
announced worldsheet equation as there. Neither this assumption
nor the sign calculation is needed for
[local existence](induction.md).

## Measurement

On the fourfold take the five hard covectors
$p_1=e^1,\ldots,p_4=e^4,p_5=-\sum_{j=1}^4p_j$.
Append $g-2$ small real waves with independent parameters
and velocities $u,v,w_1,\ldots,w_{g-4}$ in four dimensions.
Balance at the fifth hard wave. Let $R_g(u,v)$ denote the
coefficient of the product of the squares of all these parameters
in the primary vertex, keeping the nonzero $w_i$ fixed.
For independent real $u,v$ one has
$$
       \boxed{\displaystyle
       6 R_g(u,v)-[s^2] R_g(u+s v,u+s v)>0.}                          \tag{1}
$$
For dependent $u,v$ the difference is zero. The second term
uses only the diagonal of the two designated slots. In
particular (1) distinguishes the actual tensor from the
fully symmetric polarization of its values on repeated
directions. That polarization gives zero in (1) even with
the other slots fixed arbitrarily.

To measure $R_g$ on the fivefold, lift those waves with fifth
coordinate zero and append $g$ more independent small waves
with velocity $e^5$, retaining the same balancing rule. At the
coefficient quadratic in all $2g-2$ new slots, the fivefold
value is $g!R_g$ by
[collinear dimensional reduction](../../README.md#transverse-order-along-a-collinear-fivefold-configuration).
Use the fifth hard momentum as absorbed root, the first as a
vector polarized by $e_2$, and the others as scalars. The
elementary $Q_g\phi(0)$ on these labelled waves gives
$$
                 \frac{(-1)^g\,g!}{(2\pi i)^{5g}}\,R_g.
$$
Indeed the root evaluates to $-1$ at zero parameters, and
its recoil is killed by quadratic softness. The one-edge term
is the entire elementary primary response because the
positive-loop marked graphs would have a bridge. Thus (1)
is a linear test on the integrated coefficients. It does
not use an estimate on the absolute values of individual
Schwinger integrals.

## Two free columns of the determinant

Use the leading Betti derivative on the five hard marks as
in the soft theorem. Its target has complex dimension $4g$,
and its generic image has dimension $3g+2$. The remaining
columns are $a\otimes\operatorname{ev}_z$ for the soft
directions $a$, with $\operatorname{ev}_z$ evaluation of
the $g$ holomorphic differentials at the corresponding point.
The squared absolute determinant integrates coefficientwise,
as is justified by finite interpolation in the primary
integral. Work first modulo the hard image. Write $Y$ for
this quotient of dimension $g-2$ and
$$
             T_a:\mathbb C^g\longrightarrow Y,\qquad
                         e\longmapsto [a\otimes e].
$$
These maps depend linearly on the velocity. All rank and
linear dependence assertions below can be tested by minors
before passing to the quotient.

Fix also the $g-4$ soft points of the directions $w_i$. Where
their columns are independent modulo the hard image, quotient
by them to dimension two. Dependent columns give zero.
Choose any frame of the final quotient and use a basis of
holomorphic differentials orthonormal for the curve integral
of a form against its conjugate. Let $X,Y'$ be the two-by-$g$
matrices of the resulting maps from $T_u,T_v$. All changes
of frames enter the conditional integral by one common
positive factor independent of $u,v$. Integrating the last
two free points, off deleted diagonals of measure zero, gives
apart from that factor
$$
          B(X,Y')=\sum_{i,j}|\det(X_i,Y'_j)|^2
                  =\det(A+D)-\det A-\det D,
          \quad A=XX^*,\quad D=Y'Y'^* .                              \tag{2}
$$
Here the subscripts are columns, and the last equality is
the two-row minor expansion on the concatenation. The first
equality follows by expanding the two point evaluations in
the orthonormal basis. The other fixed columns do not depend
on these two points, since their momenta are zero before
taking the first nonzero coefficient. The use of this
conditional integral is legitimate by the nonnegative
squared determinant and finiteness for every real test.

Put $C=(XY'^*+Y'X^*)/2$. The conditional value of (1) is
$$
       6 B(X,Y')-[s^2]\,2\det(A+2sC+s^2D)
                         =4\big(B(X,Y')-2\det C\big).
$$
It is nonnegative. For $X$ of rank two apply a common left
basis change and a common right unitary transformation to
put $X=(I_2,0)$. These operations change the expression by
a common strictly positive factor. Write $Y'=(M,N)$,
$J=(M+M^*)/2$ and $K=(M-M^*)/2$. In the new coordinates
$$
     B(X,Y')-2\det C
       =\lVert N\rVert^2+\lVert K\rVert^2+
                   2\left\lVert J-\tfrac12\operatorname{tr}(J)I_2
                                                       \right\rVert^2
$$
using squared Frobenius norms. Thus equality at full rank
requires a real scalar multiple of $X$. Continuity gives
nonnegativity also at lower rank.

## Why strictness survives integration

For any fixed real nonzero $a$, the map $T_a$ is onto at a
generic hard pointed curve. Indeed the simultaneous soft
theorem on the fourfold gives a positive coefficient with
all $g-2$ velocities equal to $a$, so the indicated columns
span somewhere. These are real analytic rank tests on the
connected smooth pointed moduli, using local period coordinates
on the cover. Their nonzero locus is dense. We can impose
any finite number of these generic conditions together.

For any independent $u,v$ the maps $T_u,T_v$ are linearly
independent as complex matrices at a generic hard point.
If they were generically dependent, the same would hold for
the transforms of $u,v$ by all permutations of the five
simplex vectors. Indeed a permutation of labels followed by
the induced constant linear frame change identifies the hard
images and the soft maps. The induced representation on
two-vectors has no proper nonzero invariant subspace. A finite
verification suffices here. On the basis of four independent
simplex vectors the last vector is minus their sum. Form the
six-by-six matrices of all second exterior powers. The
[exact computation](contrast.py) gives rank $36$ for their
span by integer elimination, so the transforms of any nonzero
$u\wedge v$ span the entire exterior square. It would follow
that the linear map $a\mapsto T_a$ has rank one at a generic
point. Each of the five $T_{p_i}$ is onto there, so all
five would have the same kernel of dimension two. But the
$i$th hard mark tangent gives
$T_{p_i}\operatorname{ev}_{z_i}=0$. Already three generic
canonical evaluations are independent, since all evaluations
span and $g\ge4$. This is a contradiction.

Choose a hard point satisfying the above properties, including
surjectivity of each $T_{w_j}$. There is a vector $e$ for
which $T_u e$ and $T_v e$ are independent. Otherwise a
surjective linear map of output dimension at least two
would be pointwise collinear with another map. Varying an
input over its kernel first shows that the second map kills
that kernel, and the resulting endomorphism preserving every
line is scalar. Now complete these two outputs to a basis of
$Y$ by the $g-4$ columns $T_{w_j}\operatorname{ev}_{z_j}$.
Each such family spans $Y$ separately, so the points can be
chosen successively and distinct. The quotient keeps the
two outputs on $e$ independent. In particular $X$ is onto
and $Y'$ is not its scalar multiple. Strictness in (2)
therefore holds on an open set of positive measure. This
proves (1), including when all companion velocities coincide.
The dependent case follows directly by homogeneity.

## The genus-four coefficient and Hessian rank

Use the [orbit basis](top.md#gram-formula) for the primary
trace, with no division by $2g-1$ in the trace coefficients.
Write its degree-$g-2$ polynomial in the inverse Gram matrix
as $P$. At the fixed hard simplex in five coordinates let
$H$ be the symmetric matrix of the diagonal quadratic
insertion, i.e. the scalar Hessian in the generating
polynomial. Write
$$
           H=\begin{pmatrix}L&b\\b^{\mathsf T}&c\end{pmatrix},
                   \qquad S=L-bb^{\mathsf T}/c.
$$
The diagonal maximal symbol is exactly
$$
                            c^g P(S).                                \tag{3}
$$
Indeed on the hard four-plane the inverse metric restricts
to $S^{-1}$ and the determinant factor is
$(\det H)^g=c^g(\det S)^g$. The formula is polynomial
since $\deg P=g-2$. It holds on singular metrics by extension.
For $b=0$ the coefficient of $c^g$ chooses $g$ axial dyads
among $2g-2$ slots. It follows from the fivefold measurement
above that the polarization of $P$ on the remaining dyads is
$(2g-2)!/(g-2)!$ times the fourfold coefficient $R_g$.
Thus the repeated direction alone sees only $P(uu^{\mathsf T})$.
Recovering $P$ by fully symmetric polarization in the
individual vector entries instead of the dyads would violate
(1).

At $g=4$ let $\alpha_1,\alpha_2,\alpha_3$ be the coefficients
of the double edge, adjacent pair and disjoint pair in $P$.
The following are exact polynomial evaluations of the three
basis elements at $u=e^1,v=e^2$ before division by $360$.

| Orbit | Polarized on $uu^{\mathsf T},vv^{\mathsf T}$ | $[s^2]$ on $(u+s v)(u+s v)^{\mathsf T}$ | Six times first minus second |
|---|---:|---:|---:|
| Double | 1 | 6 | 0 |
| Adjacent | $9/2$ | 9 | 18 |
| Disjoint | 3 | 6 | 12 |

Consequently the new linear reading is
$$
                      \boxed{3\alpha_2+2\alpha_3>0.}                 \tag{4}
$$
For general $u,v$ the left side of (1) at this genus is
$$
      \frac{3\alpha_2+2\alpha_3}{36}
       \big((u^{\mathsf T}Ju)(v^{\mathsf T}Jv)
                             -(u^{\mathsf T}Jv)^2\big),
         \qquad J=I_4-\tfrac15\mathbf1\mathbf1^{\mathsf T}.
$$
This follows by expanding the three orbit sums, checked as
a polynomial identity in eight variables. The diagonal
readings in this degree have dimension two. Indeed the
first is $\sum_{i<j}(u_i-u_j)^4$ with $u_5=0$. The second
is $3/2$ times the first, by summing
$a^2 b^2+a^2(a-b)^2+b^2(a-b)^2=(a^4+b^4+(a-b)^4)/2$
on triples. The third vanishes at $e^1$ but is positive at
$e^1+e^2$. Thus (4) tests precisely a direction lost by
diagonal evaluation. The two-velocity test needs only
Hessians supported on a three-space including the axial line.

In general the least rank bound sufficient to separate
**all allowed** leading symbols in this trace space is
$\min(5,g-1)$ for $g\ge3$. This concerns determination
from all Hessians up to that rank. In (3), for $c\ne0$
the rank of $H$ is one plus that of $S$. A degree $g-2$
polynomial on symmetric four-by-four matrices is determined
by values on sums of at most $g-2$ dyads by polarization,
and of course by all rank-four matrices. Conversely for
$1\le r<\min(5,g-1)$ take
$$
          P(S)=[t^r]\det(I_4+tJS)\,
                              (\operatorname{tr} JS)^{g-2-r}.
$$
The indicated polynomial is invariant since $J$ is the
metric of the five simplex vectors, so the basis theorem
applies. It vanishes at rank less than $r$ and is nonzero
at a positive semidefinite matrix of rank $r$. It is
invisible at all Hessians of rank at most $r$, also when
$c=0$ by polynomial continuity on the rank variety.
This proves sharpness. Equation (1) adds the physical
statement that already the first loss of information at
rank two matters for the actual primary integral.

The [receipt](contrast.json) checks the group span, the
three degree-two polynomial identities, the sharp rank
examples and the conditional determinant formula. For the
latter it expands a general complex two-by-three matrix
against the normalized first matrix. The Hessian in the
twelve real variables has rank eleven. Extra columns only
add squared norms.

~~~sh
python3 -B contrast.py | cmp - contrast.json
~~~
