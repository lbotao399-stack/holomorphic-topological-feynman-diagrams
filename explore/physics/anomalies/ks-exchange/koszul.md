# Local exactness for a primary vector and its scalar descendant

In the holomorphic integrated complex take the gauge ghost $A$, the
primary vector ghost $\mu$ and the degree-zero scalar $\phi$ of the
first descendant. The linear differential is
$d\phi=\operatorname{div}\mu$, $dA=d\mu=0$ on holomorphic jets.
This is the primary vector and scalar pair in
[Costello–Li, (21) and (24)](https://arxiv.org/pdf/1905.09269#page=10).
The letter $\phi$ has no propagator by (28). The claim here concerns
the linear differential and local polynomial coefficients. The
[transverse calculation](transverse.md) supplies its scalar-degree-zero
input for the obstruction.

**Exactness.** At any fixed arity $R\ge2$, after imposing total
momentum conservation, the homology of this differential in
positive scalar multiplicity is zero. At multiplicity zero the
quotient is exactly evaluation on transverse vector arguments.
These statements hold for homogeneous, gauge-invariant,
volume-preserving linear-invariant, graded-symmetric local cochains.
In particular an arbitrary dependence on scalar and vector momenta
is permitted. There is no division by a momentum and no exception
at zero or coincident momenta.

## Labelled polynomial complex

Number all $R$ labels from one. Give each an incoming covector
$p_i$ and eliminate $p_R=-\sum_{i<R}p_i$. This imposes precisely
the integration-by-parts relation on plane-wave coefficients.
Fix the set $K$ of closed labels. A label in $K$ can be a scalar
or a vector. All other labels are gauge letters. Write $z_i$ for a
formal vector polarization at closed label $i$ and define the
contraction polynomial
$$
 f_i=p_i(z_i)=\sum_{a=1}^3 p_{i,a} z_i^a .
$$
Use the polynomial ring in the independent momentum coordinates
and all $z_i$ over the complex numbers. Gauge tensors are spectator
coefficients.

For the calculation represent the choice of a scalar at label $i$
by an exterior symbol $e_i$. On exterior products in increasing
order take the Koszul differential $\partial e_i=f_i$, extended
as an odd derivation with all polynomials treated as coefficients.
Select multidegree one at each closed label, assigning degree one
there both to $e_i$ and to its vector coordinates $z_i^a$. A scalar
then has no vector coordinate and a vector has exactly one. This
complex has the physical signs after a diagonal change of basis.
Indeed for scalar set $J$ the physical sign of varying $i\in J$
is $(-1)^{i-1-\#\{j\in J:j<i\}}$ because all non-scalar letters
are odd. The Koszul sign is $(-1)^{\#\{j\in J:j<i\}}$.
Multiplying the $J$-component by
$\prod_{i\in J}(-1)^{i-1}$ intertwines the two rules. Below we
also change $e_R$ to $-e_R$ if $R$ is closed so its differential
has positive leading coefficient.

## Leading monomials, regularity and radicality

Choose a lexicographic order with vector variables before momentum
variables. Within each vector put its first coordinate first,
except for $z_R$ where the second coordinate comes first. Order
the second components of the momenta with $p_{1,2}$ first. The
monic differentials have leading monomials
$$
 M_i=z_i^1 p_{i,1}\quad(i<R),\qquad
 M_R=z_R^2 p_{1,2}\quad(R\in K).
$$
The second formula uses the eliminated momentum. These monomials
are pairwise coprime, even when **every** slot is closed.

For any subset of the equations, ordinary division gives a unique
remainder supported on monomials divisible by none of its $M_i$.
For a direct check, write the monic equations as $M_i+r_i$.
When both $M_i$ and $M_j$ divide one monomial, their product
divides it. Reducing these factors in either order gives the
same product $r_i r_j$ on that part. Induction on the leading
monomial proves uniqueness. Hence the standard monomials give a
basis of the quotient. The equations are a regular sequence in
any order. Indeed multiplying a nonzero remainder by the next
equation leaves its leading monomial times the new $M_i$ untouched
by division by the previous equations. All equations have zero
constant term, so their ideal is proper.

The ideal is in fact **prime**. None of the $M_i$ uses a third
momentum component. Consequently multiplying a nonzero standard
remainder by the polynomial
$$
 D=\prod_{i\in K}p_{i,3}
$$
still gives a nonzero standard remainder. Even the eliminated
factor $p_{R,3}=-\sum_{i<R}p_{i,3}$ is a nonzero polynomial in
those components. The quotient therefore embeds in its localization
where $D$ is invertible. There every equation solves for its own
$z_i^3$, leaving a localized polynomial ring, hence a domain.
This proves primeness and radicality before localization. In
particular a polynomial vanishing on all transverse inputs has
zero remainder. One can test this on the dense patch $D\ne0$
by substitution in the localized polynomial ring. The injection
excludes any extra class supported where momenta vanish. The
localized expressions serve only to prove this implication.
Division for the local lift below is ordinary polynomial division.

## Explicit polynomial lift

For a monomial $m e_J$ attach the weight
$m\prod_{j\in J}M_j$, ordered as above. The differential preserves
or lowers this weight. At the largest weight $W$ the terms that
preserve it give exactly the alternating boundary of subsets of
$$
 I(W)=\{i\in K:M_i\text{ divides }W\}.
$$
Indeed a subset $J$ occurs with monomial
$W/\prod_{j\in J}M_j$, which exists for every subset of $I(W)$
by coprimality. Removing one exterior label has coefficient its
usual alternating sign, since the defining polynomials are monic.

Take a cycle with $s>0$ scalar letters. At its largest weight
$I(W)$ is nonempty. Choose the smallest $i\in I(W)$ and contract
the boundary complex by wedging $e_i$ on the left. Concretely,
ignore terms already containing $i$. In the others divide the
monomial coefficient by $M_i$, which divides it exactly, and
insert $e_i$ with the sorting sign. On the fixed-weight subset
complex the boundary applied to this insertion plus the insertion
applied to the boundary is the identity. Thus subtracting the
full differential of the resulting lift removes the entire top
weight. Repeat at smaller weights. For $s=0$ the same procedure
works if the transverse restriction is zero. In that case ordinary
division ensures that a nonzero residual always has leading
monomial divisible by some $M_i$. The weight decreases strictly
and the fixed degrees contain only finitely many monomials.

This proves exactness and gives a terminating polynomial algorithm.
It preserves the multidegree-one condition. If there are no vector
letters available to replace, a cycle that would require such a
lift is necessarily zero.

## Grading and symmetry

Each lift adds one scalar, removes one vector and lowers momentum
degree by one. Thus a four-active-letter obstruction at order
$\lambda^{n-1}$, with $m$ vectors and $s$ scalars, has its
primitive among three-active-letter action terms with $m-1$
vectors and $s+1$ scalars. Indeed
$$
 3n-2(m-1)-3(s+1)=(3n-2m-3s)-1.
$$
The full arity $R$ stays fixed. The scalar has dimension three
in the scaling of §II.I of the cited paper. At each $n$ the
nonnegative degree forces $s\le n$. A degree-zero residual in
the kernel with no allowed primitive is zero. No negative
derivative order or negative string order is introduced.

The ordered division is a way of solving a labelled linear
equation. Its choice of coordinates need not itself be covariant.
At fixed degrees the spaces are finite-dimensional. The physical
differential commutes with linear volume-preserving changes of
coordinates, gauge transformations by the constant gauge group
and permutations of the full labels with the physical graded
signs. Thus the exactness descends to invariant cochains by
complete reducibility, or by averaging the transported solution
over compact forms and the finite permutation groups. The
gauge colour indices are unchanged by division. The same
argument preserves finite outer symmetries. An invariant solution
can also be obtained by solving the homogeneous linear symmetry
conditions together with the polynomial differential in that
finite degree. No coordinate choice in the proof removes any
external momentum. Nonlinear gauge consistency of the inhomogeneous
right hand side requires the integrated graph identity separately.

## Exact algorithm check

Run `python -B koszul.py` in this directory using the standard
library. The script checks the transport of the physical signs,
the differential square, local polynomial lifting and slot
multidegrees. It uses zero-based labels. For each spectator
count $s$ it tests all $m=1,2,3,4$ at arity $4+s$, all subsets
with $s+1$ scalar slots, and every choice of coordinates on
the remaining vector slots. The test momentum monomial has
the least nonnegative degree of the required residue modulo three.

| Scalar multiplicity $s$ | Input cycles | Monomials returned |
|---:|---:|---:|
| 0 | 142 | 142 |
| 1 | 334 | 376 |
| 2 | 643 | 643 |
| 3 | 1,096 | 1,135 |
| 4 | 1,720 | 1,720 |

These are exact controls of the algorithm. The regular sequence
and contraction arguments establish all arities.
