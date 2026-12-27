# Which transverse symmetries survive quantization?

Fix $K\ge2$ colours and either $e=0$ branch of the
[regular M2 algebra](regular.md). Use its **traceless factor**,
with polynomial jets in $z,w$. Write $HH^1$ for derivations of this
associative algebra modulo inner derivations $a\mapsto[U,a]$.
At fixed numerical $\epsilon_1=\hbar/(4\pi^2)$ the complete list is

$$
\begin{array}{c|c}
 & HH^1\ \text{as a Lie algebra}\\\hline
 \epsilon_1=0 & \operatorname{Der}_{\mathbb C}\mathbb C[z,w]\\
 \epsilon_1\ne0 & (\mathbb C[z,w]/\mathbb C,\ [\, ,\,]_{\rm Moyal})
\end{array}
$$

In the first row a vector field acts on the polynomial labels of
all currents. In the second row the bracket on two waves of area
$x$ has multiplier $2\sinh(\epsilon_1x/2)/\epsilon_1$.
A polynomial $f$ acts by the [divided commutator](outer-action.md)
$$
 D_f(a)=\left.\frac{[S(f),a]}e\right|_{e=0},\qquad S(f)=e\,t(f).
$$
At first order in $\epsilon_1$, the [local obstruction](anomaly.md)
to lifting a classical field $P\partial_z+Q\partial_w$ at a point $p$ is
$$
 -K(\partial_zP+\partial_wQ)(p)\,C_2 ,
$$
where $C_2$ is the zero-mode colour Casimir in the defining trace.
Every field that passes all these tests lifts to all orders.
For continuous derivations over $\mathbb C[[\epsilon_1]]$ the second
row becomes $(\mathbb C[z,w]/\mathbb C)[[\epsilon_1]]$
with the same bracket. The completion is in the loop parameter only.

## Linear and nonlinear symbols

Use the diagonal filtration of
[Gaiotto–Rapčák–Zhou (GRZ), (2.10)–(2.13)](https://arxiv.org/abs/2309.16929v3).
A traceless current $T_{m,n}(X)=T(z^m w^n X)$ has weight $m+n+1$.
Parameters have weight zero. By the [ordered basis](regular.md#ordered-basis)
the associated graded algebra is the symmetric algebra on the
polynomial currents $\mathfrak{sl}_K[z,w]$. The leading commutator
lowers weight by one and is the Poisson bracket extending
$$
 [aX,bY]=ab[X,Y]\qquad (a,b\in\mathbb C[z,w]).
$$
For homogeneous $f$ of degree $d\ge1$ the leading action of $D_f$
has shift $d-2$. It sends $aX$ to $\{f,a\}X$, where
$\{f,a\}=\partial_z f\,\partial_w a-\partial_w f\,\partial_z a$.

Every derivation has finite shift. Indeed the constant and linear
currents generate. For a linear form $l$ and $m\ge2$,
$$
 [T(l X),T(l^{m-1}Y)]=T(l^m[X,Y]).
$$
This follows by collinearity in the [ordered relation](ordered.md)
or rotation of the pure modes in GRZ. Traceless matrices are spanned
by brackets and pure powers span each polynomial degree. The largest
weight shift on a finite basis of these generators therefore bounds
the shift on all words, by induction using the commutator bound.

At the highest shift $s$ of a nonzero derivation, take its symbol.
It is a Poisson derivation, hence on currents a Lie cocycle with
values in their symmetric algebra. Explicitly the map $c$ obeys
$$
 c([u,v])=\{u,c(v)\}-\{v,c(u)\}.
$$
Here braces on the right denote the current Poisson bracket.
Split the values by polynomial length $r$ in the currents. Only
finitely many lengths occur since brackets with a current preserve
length and the constant and linear modes generate the current Lie
algebra. Length zero vanishes by perfectness.

At length one, subtract an inner symbol to make $c$ vanish on
constant colours. Whitehead's first lemma applies since the images
of a basis of constant colours lie in a finite-dimensional colour
submodule. By equivariance and simplicity of the adjoint representation,
$c(aX)=v(a)X$. The cocycle identity gives
$v(ab)=a v(b)+v(a)b$. Thus $v$ is a polynomial vector field.
No nonzero such field is inner. A linear implementer commuting
with every constant colour would be an invariant adjoint vector.

## Why extra outer symmetries cannot hide in products

For $r\ge2$ embed the symmetric power by symmetrization in the
ordered tensor power. Its elements are $\mathfrak{sl}_K^{\otimes r}$-valued
polynomials in $r$ points of the plane. Evaluate at an ordered
configuration of distinct points $p_1,\ldots,p_r$.
Currents act on the resulting tensor by the adjoint action in each
factor at its own point.

Evaluation of currents maps onto $\mathfrak{sl}_K^{\oplus r}$
by interpolation. Its kernel is $\mathfrak{sl}_K\otimes I$, with
$I$ the ideal of the points. The kernel acts trivially on the
tensor. The cocycle restricted to the kernel therefore factors
equivariantly through its abelianization
$$
 \mathfrak{sl}_K\otimes(I/I^2)
 =
 \bigoplus_{\substack{1\le i\le r\\\mathrm{evaluation\ points}}}
 \mathfrak{sl}_K\otimes(\mathfrak m_i/\mathfrak m_i^2),
$$
where $\mathfrak m_i$ is the ideal of $p_i$. This uses perfectness
and pairwise comaximality, also for the squared ideals.
Only the $i$-th colour algebra acts on the $i$-th summand.
There is no map to the tensor since every other factor has zero
invariants. Whitehead's first lemma on $\mathfrak{sl}_K^{\oplus r}$
now makes the evaluated cocycle inner. The implementer is unique
since the tensor has no invariants. This fibre calculation also
follows from [Neher–Savage, Theorem 3.7](https://arxiv.org/abs/1103.4367).

The implementer is polynomial. The linear system for its brackets
with just the constant and linear generators has polynomial entries
and full column rank at every distinct configuration. Indeed those
generators generate the whole evaluation algebra under brackets.
Inverting any nonzero maximal minor gives a regular local solution.
Uniqueness glues these solutions to one rational function regular
off the pair diagonals. Each diagonal has complex codimension two.
A reduced denominator would have a hypersurface of poles, so is
constant. Uniqueness also gives permutation symmetry. The bracket
identity extends by polynomial equality across the diagonals.
This supplies the inner symbol in the symmetric power, taking its
weight $s+1$ component for shift $s$.

At $\epsilon_1=0$ the algebra is the enveloping algebra of the current
Lie algebra by [GRZ (2.3) and Corollary 2](https://arxiv.org/abs/2309.16929v3).
Equivariant Poincaré–Birkhoff–Witt symmetrization identifies it
as a current module with the symmetric algebra just used.
A Lie cocycle on the generators extends to a derivation of the
enveloping algebra by Leibniz. This proves the first row.

## Excluding dilations at fixed nonzero coupling

Lift each inner symbol by an ordered word and subtract its adjoint.
The remaining symbol at shift $s$, if present, is a field
$P\partial_z+Q\partial_w$ with homogeneous coefficients of degree $s+1$.
Suppose its divergence is nonzero. Then $s\ge0$. Commuting the
derivation $s$ times with the exact translations
$D_z=\partial_w,\ D_w=-\partial_z$ can select any nonzero coefficient
of that divergence. This gives a shift-zero derivation with linear
symbol of nonzero trace. All trace-free linear fields are generated
by quadratic $D_f$. Subtract them and rescale to obtain a derivation
with Euler symbol $z\partial_z+w\partial_w$.

It kills $T_{0,0}(X)$ since its values there are scalars and
constant colours are perfect. On $T_{1,0}(X),T_{0,1}(X)$ it acts by
the identity plus terms of weight at most one. Equivariance makes
those extra terms scalar multiples of $T_{0,0}(X)$. Take a defining
trace orthonormal basis $X_i$ of traceless Hermitian matrices.
The [equal-colour jump](modules.md) is
$$
 \sum_{\substack{1\le i<K^2\\\mathrm{trace\ basis}}}
 [T_{1,0}(X_i),T_{0,1}(X_i)]=-K\epsilon_1 C_2,\qquad
 C_2=\sum_{\substack{1\le i<K^2\\\mathrm{trace\ basis}}}T_{0,0}(X_i)^2 .
$$
The correction terms commute with the opposite jet of the same colour.
Applying the derivation gives $-2K\epsilon_1 C_2=0$, impossible in
the ordered basis.

Consequently $\partial_zP+\partial_wQ=0$. A nonzero residual field has $s\ge-1$. The polynomial
$$
 f=\frac{zQ-wP}{s+2},\qquad -\partial_w f=P,\quad \partial_z f=Q
$$
also works for the constant fields at $s=-1$. Subtract $D_f$.
Each step lowers the shift, which cannot fall below $-2$ on a
nonzero derivation by the generating set. This proves surjectivity.
The same symbols prove injectivity since a nonconstant $f$ has
a nonzero outer vector field at its highest degree.

## The bracket and a six-loop translation

The [scalar response](scalar-response.md) gives the indicated
Moyal bracket modulo inner derivations. One can also compute it
without the graph induction. In the quotient GRZ (A4) and the
[trace splitting](regular.md#centrality) give, for $n\ge3$,
$$
 [D_{z^3},D_{w^n}]
 =3nD_{z^2w^{n-1}}+
 \frac{\epsilon_1^2}{4}n(n-1)(n-2)D_{w^{n-3}} .
$$
For $n<3$ use (A2). Commuting with $D_{z^2}$ generates every
second argument since it commutes with $D_{z^3}$. Rotations give
all first cubics. The polynomials whose bracket works against
every second argument form a Lie subalgebra by Jacobi. It is the
whole space by $[z^3,z^{n-2}w]_{\rm Moyal}=3z^n$ for $n\ge2$
and rotations, starting with the linear and quadratic cases (A2).

For example, **in the quotient**,
$$
 \boxed{\displaystyle
 [D_{z^7},D_{w^8}]
 =56D_{z^6w^7}+2940\epsilon_1^2D_{z^4w^5}
 +8820\epsilon_1^4D_{z^2w^3}+630\epsilon_1^6D_w .}
$$
The last term acts on current labels by $-630\epsilon_1^6\partial_z$.
No change of the implementers by inner derivations alters that
class. In the same normalization $[D_{z^9},D_{w^{10}}]$ contains
$14175\epsilon_1^8D_w$. The [coefficient check](scalar_response.py)
uses the individual bidifferentials.
The [nonzero colour curvature](outer-action.md) and the
[no-lift result](no-lift.md) explain why a representative-level
Lie identity with the ordinary degree bounds is impossible.

## Including the central observables

At fixed parameters write $B=\mathbb C[S_{m,n}:m,n\ge0]$ for the
[free scalar factor](regular.md). On the full polynomial line
algebra the answer is
$$
 (B\otimes HH^1(\text{traceless factor}))\rtimes
 \operatorname{Der}_{\mathbb C} B .
$$
Indeed the traceless centre is scalar by the
[leading-symbol test](no-lift.md). Every derivation preserves the
centre $B$. Extend its restriction trivially on the traceless
currents and subtract. The remaining derivation is $B$-linear.
Only finitely many scalar monomials occur on the finite generating
set of the traceless factor, so their coefficients are ordinary
derivations there. Inner derivations split coefficient by coefficient.
The last factor differentiates the coefficients of the first one.
