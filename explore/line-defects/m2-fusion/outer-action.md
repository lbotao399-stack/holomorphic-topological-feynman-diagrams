# The colour Casimir in the scalar action on M2 currents

Work at either $e=0$ branch of the [regular line algebra](regular.md).
For $K\ge2$ the [scalar response](scalar-response.md) acts on the
traceless currents by derivations modulo inner derivations.
An inner derivation acts by commutation with an element of the
traceless algebra. The quotient action is faithful on Moyal
polynomials modulo constants. It gives [every outer derivation](derivations.md).

A single measured discrepancy in the cubic transformations is enough
to rule out a strict action preserving the diagonal filtration.
The same discrepancy on two defining lines gives the exact factor
$-6\epsilon_1=-3\hbar/(2\pi^2)$ from the antisymmetric to the symmetric
colour channel.

## Divided commutators

For a polynomial $f$ in $z,w$ use the scalar letter $S(f)=T(f\,1)$.
For a word $a$ in traceless currents the derivation is
$$
 D_f(a)=\left.\frac{[S(f),a]}e\right|_{e=0}.
$$
Use the [ordered basis](regular.md#ordered-basis) for division.
This is independent of the lift of $a$ since $S(f)$ is central modulo $e$.
The adjoint of the unscaled $t(f)$ preserves the intersection generated
by traceless letters and $e^2 t$, so the specialization stays in
the traceless factor. Constants act trivially.

Write $[f,g]_{\rm Moyal}$ for the polynomial bracket with multiplier
$2\sinh(\epsilon_1 x/2)/\epsilon_1$ at area $x$.
By [the scalar equation](scalar-response.md#line-and-fusion),
$$
 [D_f,D_g]-D_{[f,g]_{\rm Moyal}}
 =
 \operatorname{ad}\left.
 \left(\frac{[S(f),S(g)]-e S([f,g]_{\rm Moyal})}{e^2}\right)
 \right|_{e=0}.
$$
Indeed the numerator belongs to $e^2$ times the regular algebra.
One may evaluate all the specialized central letters at zero on the
right. This commutes with taking the commutator against $a$ since the
left side already lies in the traceless factor. This proves the Lie
identity in the quotient by inner derivations. Adding an inner
derivation at each input is precisely the freedom in lifting this
quotient action.

## The first curvature from the ordered triangle

Use $C_2=T_{0,0,0,0}(\Omega_{\mathfrak{sl}_K})$, the
[zero-mode Casimir](modules.md) for the defining trace.
In the [two-ghost heat identity](ordered.md), each nonzero
positive-cycle graph has distinct vertices at the two scalar ghosts.
Each costs at least one area power. The two holomorphic current
blocks supply another $h$ powers for $h$ folded cycles.
At area degree three only $h=1$ remains, with $J_1(1,X)=eX$
at both vertices. For the two orderings of the [triangle](colours.md#triangle),
the inverse trace on the probes gives the symmetric Casimir
$C_2+S_{0,0}^2/K$. With pendant fractions $u,v$ the coefficient is
$$
 (3!)^2\frac{\epsilon_1 e^2}{2}\,2
 \int_0^1du\int_0^{1-u}dv\,uv
 =\frac32\epsilon_1 e^2 .
$$
The positive triangle is on the same side of the identity as the
commutator. Subtracting it from the bulk output yields the exact
ordered relation
$$
 [S_{3,0},S_{0,3}]
 =9e S_{2,2}+\frac32 e(e^2+\epsilon_1^2)S_{0,0}
 -\frac32\epsilon_1 e^2\left(C_2+\frac{S_{0,0}^2}{K}\right).
$$
This also follows from [GRZ (A4)](https://arxiv.org/pdf/2309.16929v3#page=9)
and the [traceless splitting](regular.md#centrality). Both terms
involving only $S_{0,0}$ commute with every mode even before
specialization. Therefore
$$
 \boxed{\displaystyle
 [D_{z^3},D_{w^3}]-9D_{z^2w^2}
       =-\frac32\epsilon_1\operatorname{ad}C_2 .}                 \tag{1}
$$
The Casimir is central among the constant colours. It acts nontrivially
on higher currents.

## Two defining lines

Choose $\epsilon_3=0$ and $\epsilon_2=-K\epsilon_1\ne0$.
Use the [defining oscillators](oscillators.md) with
$[p_i,q_i]=\epsilon_2$ on line $i=1,2$, and the
[separated coproduct](separated.md) $\Delta$ with shift $\tilde w$.
The two zero-mode actions add. If $P$ exchanges the two defining
colour factors, the inverse traceless trace tensor is $P-1/K$.
Thus
$$
 \begin{aligned}
 \Delta C_2
 &=2(K-1/K)1+2(P-1/K)\\
 &=(2K-4/K)1+2P .
 \end{aligned}
$$
On either single defining line the Casimir is scalar. On two lines
its eigenvalue on the symmetric colour subspace exceeds that on
the antisymmetric subspace by **four**, independently of $K$ and
separation.

For $H=\operatorname{diag}(1,-1,0,\ldots)$ put $a=T_{0,1}(H)$.
Write $H_i$ for $H$ acting on colour factor $i$.
The coproduct on this pure $w$ mode gives
$$
 \Delta a=H_1 q_1+H_2(q_2+\tilde w).
$$
With $e_i$ the defining basis, take the antisymmetric input
$e_1\otimes e_2-e_2\otimes e_1$. The output is
$$
 (q_1-q_2-\tilde w)(e_1\otimes e_2+e_2\otimes e_1).
$$
Consequently, with the projectors $(1\pm P)/2$,
$$
 \boxed{\displaystyle
 \frac{1+P}{2}
 \Delta\!\left(([D_{z^3},D_{w^3}]-9D_{z^2w^2})(a)\right)
 \frac{1-P}{2}
 =-6\epsilon_1\,\frac{1+P}{2}(\Delta a)\frac{1-P}{2}.}          \tag{2}
$$
The reverse channel has the opposite sign. The right side of (2)
is nonzero since $[p_1,q_1-q_2-\tilde w]=\epsilon_2\ne0$.
The opposite branch uses two dual colours, with the same splitting.

More generally, on $N$ defining lines the constant colours still
add. Each pair contributes twice its permutation minus $2/K$.
On the colour sector of a Young diagram $\lambda$ with $N$ boxes
and at most $K$ rows the eigenvalue of the total Casimir is
$$
 NK-\frac{N^2}{K}
 +2\sum_{\substack{(i,j)\in\lambda\\\mathrm{boxes}}}(j-i).
$$
Indeed in the tensor representation the full matrix Casimir is
the sum of the products of opposite matrix units. On a highest weight
vector the diagonal terms give the sum of $\lambda_i^2$, and each
pair $i<j$ of rows gives $\lambda_i-\lambda_j$ by commuting the
raising operator to the right. Subtract the central contribution
$N^2/K$. This gives the displayed formula row by row.
On any nonzero off-diagonal block (1) multiplies the block by
$-3\epsilon_1$ times the output sum of box contents $j-i$ minus
the input sum, with the difference taken before multiplication.

## Can the curvature be removed?

The [filtration argument](no-lift.md) rules out every lift by inner
changes with the ordinary degree bounds, including changes of the
quadratic rotations. The same conclusion holds for formal inner
changes vanishing in the classical limit, without imposing a degree
bound. Indeed the cubic singlet
$$
 [D_{z^3},D_{w^3}]-3[D_{z^2w},D_{zw^2}]
 =-3\epsilon_1\operatorname{ad}C_2
$$
must vanish in a strict lift since the Moyal singlet is constant.
At order $\epsilon_1$ a change $D_f\mapsto D_f+\epsilon_1\operatorname{ad}U_f$
adds only the classical cubic actions on the four $U$'s to its inner
generator. Those actions raise the total jet degree by one on the
classical enveloping algebra. They cannot cancel the degree-zero
quadratic Casimir modulo scalars. This uses polynomial jets at each
formal order and the scalar centre proved in the filtration argument.

The [classification of the line response](line-response.md) shows
how to detect the curvature even if both off-diagonal blocks vanish.

The [heat and colour checks](scalar_response.py) evaluate the
triangle and both off-diagonal blocks on ranks two through eight.
The [matrix check](no-lift.py) also tests the shifted rotations.
