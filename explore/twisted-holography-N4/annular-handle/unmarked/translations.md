# The normal single-graviton Lie algebra at every unitary rank

Use the [physical normalization](protected.md), $\tau=1/2$ and
gauge group $U(N)$, $N\ge1$. Take lengths $p\ge2$ and retain
only the normal differentials $d\theta_i$, with no tangent jets.

**Result.** The span of these single gravitons in quantum
cohomology is closed under the secondary bracket. It is isomorphic
as an odd Lie algebra to the divergence-free polynomial polyvectors
on three-dimensional affine space with total degree at least two
and polyvector rank at most two. Both a coordinate and a vector
generator count once. The bracket is the Schouten bracket.
Lengths $p,q$ give length $p+q-2$.

The calculation includes the $U(N)$ center. It makes no large-rank
assumption and does not claim that single traces are independent
of products. The [unmarked bulk obstruction](../../../../notes/reviews/2026-12-13-protected.md)
still applies to the operations specified there.

## Odd translations

Write $b'=b/(\mathrm i g)$ and let $R_i$ be the odd derivation
$R_i C=\partial_{\theta_i} C$ of the
[ordered superfield](../../../../sources/LLC_main.tex#L4772).
For an odd triple $\rho$ of independent Grassmann parameters put
$T_\rho=\exp(\sum_i\rho_i R_i)$. Move parameters to the left of
physical coefficients. Thus
$$
 R_i\gamma^j=\sum_k\epsilon_{ijk}\beta_k,\qquad
 R_i\beta_j=-\delta_{ij} b',\qquad R_i b'=0 .
$$
The $R_i$ anticommute and $T_\rho C(\theta)=C(\theta+\rho)$.
These even translations commute with the full quantum differential.
An interaction is integrated in the odd coordinates and each inverse
pairing uses the odd delta of the coordinate difference. Translating
all odd coordinates preserves the differences, integration and
even-space kernel. Equivalently in the [fan formula](../../../../sources/LLC_main.tex#L4035)
the common translation is a Berezin change of variables.
At tree order this is translation covariance of $Q_0 C=C^2$.
Use this argument before removing the constant ghost. The other
letters have variations independent of that ghost, so translation
preserves the physical restriction. The transformations are color
independent.

For a commuting triple $a$ put $L(a)=\sum_j a_j\gamma^j$.
The translated matrix
$$
 L_\rho(a)=T_\rho L(a)
  =L(a)+\sum_{i,j,k}\epsilon_{ijk}\rho_i a_j\beta_k
    +\tfrac12\sum_{i,j,k}\epsilon_{ijk}a_i\rho_j\rho_k b'
$$
has even entries. An odd multiple of $a$ as translation parameter
fixes $L(a)$. With $\eta_i=d\theta_i$ and
$d_\theta=\sum_i\eta_i\partial_{\theta_i}$ we have
$$
 G_p(a,\rho)=\operatorname{Tr}(L_\rho(a)^p)
   =\left.\operatorname{Tr}((d_\theta C)^p)\right|_{\eta=a,\ \theta=\rho}.
$$
Indeed the even translation commutes with $d_\theta$.
The coefficients generate all the indicated operators. The degree
in $\rho$ is at most two since one translation direction fixes
the matrix.

## All pairs from one relative translation

Take commuting triples $a,b$ and $c$ forming a basis.
Write $\rho=\rho_a a+\rho_b b+\rho_c c$ and likewise for a
second independent odd triple $\sigma$. Put
$$
 \omega=\det(\rho-\sigma,a,b),\qquad
 t_*=\sigma_a a+\rho_b b+\sigma_c c .
$$
Here $t_*$ is an odd translation parameter. For homogeneous $f$
let $O_f$ denote the symmetrized trace as in the
[current calculation](fourier.md). Then
$$
 \boxed{\displaystyle
 \{G_p(a,\rho),G_q(b,\sigma)\}_{\mathcal I}
   =\tau pq\,\omega\, T_{t_*}
       O_{(a\cdot\eta)^{p-1}(b\cdot\eta)^{q-1}}
       \quad\text{in quantum cohomology}.}                   \tag{1}
$$
The positive orders vanish by the
[three odd differences](protected.md#absolute-secondary-bracket).
At tree order the top letter has no ghost partner.
The left fermion derivative of $\rho_i a_j\beta_k$ crosses
$\rho_i$, and the inverse matter contraction for these even
generating expressions is negative. The two differentiations
give $\det(\rho,a,b)+\det(\sigma,b,a)=\omega$.
All cyclic choices are equal, and the inverse color pairing on
the two fundamental traces gives $\tau$ times the joined trace.
The cochain answer is
$$
 \tau pq\,\omega\,
 \operatorname{Tr}\big(L_\rho(a)^{p-1}L_\sigma(b)^{q-1}\big). \tag{2}
$$

The difference $\sigma-t_*$ is along $b$, and the difference
$\rho-t_*$ is along $a$ up to the single odd multiple
$(\rho_c-\sigma_c)c$. The factor
$\omega=(\rho_c-\sigma_c)\det(c,a,b)$ kills every term with
this extra multiple. Thus (2) is the common translation of
the ordered trace, times its prefactor. Apply the
[adjacent exchange primitive](fourier.md#exact-physical-action)
to $L(a),L(b)$ and translate the whole primitive by $T_{t_*}$.
For one exchange $L(a)L(b)-L(b)L(a)$ use
$-\sum_{i,j,k}\epsilon_{ijk}a_i b_j\beta_k$ in that place
in the original trace, apply $-\tau pq\,\omega T_{t_*}$ and
average the chains of exchanges over all shuffles. The minus
on the prefactor compensates the odd $\omega$ when applying
the quantum differential. The result of the differential
is (2) minus the right side of (1).

Changing $c$ changes $t_*$ only by a multiple of the same
nilpotent difference. For dependent $a,b$ the answer is zero
by (2). One can also recover all coefficients by polarization
on the dense basis locus. The translated symmetrized trace in
(1) is a coefficient of $G_{p+q-2}$ by ordinary polarization.
Its degree in the common odd triple is at most two. The right
side therefore has total odd parameter degree at most three.
In particular two exterior-degree-two operators have zero
bracket in cohomology. This inference uses the exchange
boundary and need not hold on the ordered cochain.

## Identifying the algebra

Set the scalar and antifield matrices to central values
$$
 \gamma^i=x_i{\bf1},\qquad \beta_i=\tau\xi_i{\bf1},\qquad
 b'=\tau^2 z{\bf1},
$$
where $x_i,z$ are commuting, and $\xi_i$ are independent odd
variables. Here $z$ is a scalar value of the top letter.
Set the ghosts and all tangent derivatives to zero.
Divide the evaluated operator by $N$. This kills classical
boundaries because the odd superfield at these values squares
to zero. Every positive-order variation has positive tangent
derivative degree by the [charge change](../../../../sources/LLC_main.tex#L443),
so the test is valid coefficient by coefficient in the quantum
parameter.

At a central point the derivative of a single trace with respect
to a component in generator $t_A$ is the derivative of its
normalized central value times $\operatorname{Tr}(t_A)$, with
an extra $1/\tau$ on the fermion derivative. Since
$\sum_A\operatorname{Tr}(t_A)^2=N\tau$, the tree bracket on
these values is the odd biderivation
$\{\xi_i,x_j\}=\delta_{ij}$, with $z$ central. This is the
Schouten convention that a vector differentiates a scalar.

Put $\Omega=dx_1\wedge dx_2\wedge dx_3$. For homogeneous $h$
write the bivector
$$
 B_h=\tfrac12\sum_{i,j,k}\epsilon_{ijk}
       \xi_i\xi_j\partial_{x_k} h ,
 \qquad \iota_{B_h}\Omega=dh .
$$
The central values at length $p$ span the following spaces.

| Exterior degree in the normal label | Central polynomial | Condition | Dimension |
|---:|---|---|---:|
| 0 | $f(x)$ | $\deg f=p$ | $\binom{p+2}2$ |
| 1 | $\sum_i \xi_i Y_i(x)$ | $\deg Y_i=p-1,\ \sum_i\partial_iY_i=0$ | $p(p+2)$ |
| 2 | $B_h-z h$ | $\deg h=p-1$ | $\binom{p+1}2$ |

The first two rows follow from scalar traces and the
[one-fermion labels](fourier.md#all-normal-one-fermion-currents-on-the-brane).
For the last, the coefficient of $\rho_i\rho_j$ for $i<j$ in
$G_p(a,\rho)$ evaluates to
$$
 -\tau^2 (B_h-z h),\qquad
 h=p\sum_k\epsilon_{ijk}a_k (a\cdot x)^{p-1}.
$$
Two terms linear in the translated fermions require moving
the second parameter past the first fermion, whereas the top
letter enters with a plus sign. The displayed polynomials $h$
span all homogeneous polynomials of degree $p-1$ by polarization.
The three spaces are independent and the dimensions equal the
[closed normal label dimensions](protected.md#normal-laurent-modes-and-their-coefficient-pairing).
These dimensions bound the number of operators before imposing
finite-rank identities since $d_\theta G_p=0$. The central values
attain the bounds at every $N\ge1$. This proves faithfulness
on the specified span, including all lengths at once by homogeneity.

Finally evaluate at $z=0$. This is still injective since $h$ has
positive degree and $dh$ determines it. It preserves brackets
since $z$ is central. The divergence operator on polyvectors is
$\sum_i\partial_{x_i}\partial_{\xi_i}$. All three resulting
spaces are in its kernel. Every divergence-free bivector has
the stated form because its contraction with $\Omega$ is a
closed polynomial one-form. Besides graded antisymmetry the full
bracket table is
$$
\begin{aligned}
 \{f,g\}&=0,& \{Y,f\}&=Y(f),&
 \{Y,Z\}&=[Y,Z],\\
 \{B_h,f\}&=(\nabla f\times\nabla h)\cdot\xi,&
 \{Y,B_h\}&=B_{Y(h)},&
 \{B_h,B_k\}&=0 .
\end{aligned}
$$
Here $Y,Z$ denote the divergence-free vector polynomials.
The middle identity on the second line uses
$\mathcal L_Y\Omega=0$. The last follows from the divergence
product rule and the vanishing of the product of two bivectors
in three dimensions. In particular the current-current bracket
in cohomology is exactly $J_{[Y,Z]}$.

## Exact replay

From this directory with Python and python-flint run

`python3 -B translations.py | cmp - translations.json`

The [check](translations.py) computes the central ranks for every
length from 2 through 9 by row reduction. It tests 28,224 ordered
Schouten brackets on the 168 independent central labels of lengths
2 through 5, including the divergence and the top-letter correction.

The matrix test uses two colors, six independent odd translation
parameters and three fermion labels. Three frames, two choices
of completing vector and lengths 2 through 4 on both traces give
54 tests. There are 1,086 adjacent exchanges, and 156 shuffles
change the trace. The ordered product has a nonzero quartic
term in 24 tests. All such terms cancel after symmetrization.
The [exact counts](translations.json) supplement the proof for
arbitrary lengths and ranks.
