# The six-spinor comparison on the projective three-space

Let $V$ be the orthogonal space of dimension sixteen. Work first on
six ordered Dirac factors. Split their six Clifford axes as $Z\oplus
Z^*$, with $Z$ the creation space of dimension three. The exterior
model with its vacuum character is
$$
          \Sigma=\Lambda(V\otimes Z)\otimes(\det Z)^{-8}.
$$
The rotations of the axes have Lie algebra $\mathfrak{so}_6$.
Take the component of maximal isotropic planes containing the
annihilators $Z^*$. This is $\mathbb P^3$ by the half-spin realization
of $\operatorname{Spin}(6)=SL_4$. The stabilizer has Levi group on
$Z$ and abelian radical with Lie algebra $\mathfrak n=\Lambda^2 Z^*$.

## Formal coefficients and evaluation

Use the [label construction](bundle.md#the-bundle-of-formal-coefficients)
with ordinary vector labels $U$ and Gram ring
$R=\operatorname{Sym}(\operatorname{Sym}^2 U)$. Take the bundle with
fiber
$$
    R\otimes\Lambda(U\otimes Z)\otimes(\det Z)^{-8}.
$$
The lowerings in $\mathfrak n$ jointly contract two creation ends
using their Gram entry. Twist by the canonical line
$\omega=(\det Z)^{-2}=\mathcal O(-4)$, take derived sections and
shift by three. Thus section degree $c$ gives resolution degree
$i=3-c$. Write the six positive Taylor actions using the rotated
axes in each frame. As for the binary bundle, their three pieces
append a fresh singleton, replace one old end, or pair two ends with
the fresh wedge. The formulas follow by taking commutators with the
lowerings. All identities can be tested in large dimension on
independent labelled contractions. No empty closure enters. The
diagonal action is simultaneous substitution. This defines the
abelian-spinor gauge differential and vector transport. Evaluation
into the actual constant bundle with fiber
$$
          \big(\operatorname{Sym}(U\otimes V)\otimes\Sigma\big)^{O(V)}
$$
followed by the trace $H^3(\omega)\to\mathbb C$ is a chain map.
For actual coefficients the frame action on $\Sigma$ trivializes
the associated bundle before twisting.

## The four rows

Write $\lambda=(\lambda_1,\lambda_2,\lambda_3)$ for a transposed
generator diagram, padding with zeros. Before Gram contractions its
factor is $S_{\lambda^{\mathsf T}}U\otimes S_\lambda Z$. Put
$$
              \nu=(\lambda_1-8,\lambda_2-9,\lambda_3-10).
$$
This is $\lambda-(10,10,10)+(2,1,0)$ with the canonical twist and
the $D_3$ half sum of positive roots. The projective Borel–Weil–Bott
calculation gives zero if a pair sum in $\nu$ vanishes. Otherwise $i$
counts the positive pair sums. The highest weight of the left rotation
factor is the decreasing dominant even signed permutation of $\nu$
minus $(2,1,0)$. Indeed the three difference roots are already
positive and the three sum roots count the section degree by their
negative signs.

For $\lambda_1\le18$ the nonsingular possibilities are exactly the
following. Each group of four has common rotation highest weight
$(8-w,8-v,u-8)$, for $u\ge v\ge w\ge0$ and $u+v\le16$.
$$
\begin{array}{c|c}
i&\lambda\\ \hline
0&(u,v,w)\\
1&(17-v,17-u,w)\\
2&(18-w,17-u,v+1)\\
3&(18-w,18-v,u+2)
\end{array}
$$
For $\lambda_1\ge19$ the only possibilities are $i=2,3$ and the
first rotation weight is at least nine. In particular no such
representation occurs in $\Sigma$ since every torus entry in
$\Sigma$ is between $-8$ and $8$.

The corresponding actual orthogonal tensor has columns $(u,v,w)$.
Indeed vectors killed by all lowerings in $\Sigma$ are the
simultaneously traceless tensors, since on the three alternating sets
the only possible traces are between different species. Exterior Schur
duality and the ordinary orthogonal harmonic decomposition identify
their Levi highest weights as $(u-8,v-8,w-8)$ with the indicated
column bound. The longest relative Weyl element gives the rotation
highest weight in the table. Complete reducibility gives the full
decomposition since the lowering kernel in each irreducible is its
extremal Levi summand. Both determinant partners are retained. The
[orthogonal resolution](../spin-kernel.md#resolving-the-covariants)
changes positions among $2,3$ in the shifted transposed sequence to
give precisely these four terms. Every change at a position at
least four makes at least four nonempty rows.

## The actual maps on generators

For the frame bundle take the rotation matrix coefficients and the
exterior cochains of $\mathfrak n$, then Levi invariants. This computes
the sections as in the [one-dimensional calculation](bundle.md#the-bundle-of-formal-coefficients),
using the polynomial de Rham complex on the three-dimensional
additive radical. Cancel the constant isomorphisms first, before
the Gram terms. The remaining complex is minimal over $R$ and has
the generator rows just calculated. The cancellation terminates
in each label degree since a Gram term removes two exterior labels.

We show that evaluation gives the actual constant comparison on
all four indicated terms. At $i=0$ take the map from the
traceless extremal summand, projecting off the traces. This is
nonzero by the primitive orthogonal projection. On the twisted top
cohomology the map is the Serre dual of the inclusion of this
dual extremal summand in the dual rotation module. More explicitly
the dual of the evaluation at a frame tests the corresponding
primitive coefficient of the rotated tensor. It is nonzero already
at the identity. The generator comparison in degree zero is thus
an isomorphism.

For the other terms specialize the label functor to three odd
labels $W$. On the transposed shapes this gives the ordinary
$S_\lambda W$, and the Gram ring is
$\operatorname{Sym}(\Lambda^2 W)$. The specialization is exact by
taking multilinear tensors and applying the signed permutation rule.
It preserves the minimal arrows. Fix one genuine left rotation
module $L$ from the table. The resulting finite complex over the
Gram ring has exactly the four free terms displayed above. Set the
alternating Gram matrix to have only entries $12,21$ nonzero,
equal to $1,-1$. We prove that the specialized complex is exact
at $i=0,1,3$.

In the frame calculation the label space is now the symmetric
algebra on $W\otimes Z$. Dualize with factorial pairings on its
symmetric powers. The dual of section degree $3-i$ has cochain
degree $i$, by the exterior volume identification
$$
             \Lambda^{3-i}\mathfrak n
             =\Lambda^i\mathfrak n^*\otimes\det\mathfrak n .
$$
One can take these duals separately at the fixed $L$, since the
Levi center bounds the symmetric degree in every cochain. Filter
by center weight on the right rotation factor to drop its radical
action. The remaining Koszul cochain differential multiplies by
the three minors
$$
              x_{1a}x_{2b}-x_{1b}x_{2a},
        \qquad 1\le a<b\le3\quad\text{(creation labels)}
$$
in the polynomial dual of the three by three array. Here $x_{ia}$
is the variable in row $i$ of the array indexed by $W$ and column
$a$ indexed by $Z$. This follows by transposing each mixed
second derivative against the specialized Gram pairing.
The minors with column pairs $12,13$ form a regular sequence,
since they are irreducible nonassociate polynomials. Taking their
Koszul cohomology first excludes degrees zero and one. These
vanishings persist after taking Levi invariants.

In degree three the quotient is the coordinate ring of the array
whose first two rows have rank at most one. The first two rows
give only one-row representations of the column group, by the
rank-one parametrization. The free third row adds one horizontal
strip. Thus the polynomial dual has only shapes with at most two
rows. But at dual degree three the original section term has
degree zero, with the twist $(\det Z)^{-10}$. An invariant there
requires a shape with $\lambda_3\ge2$, since every weight of $L$
has entries between $-8$ and $8$. This excludes degree three as
well. The finite filtration proves the three asserted exactness
statements after the specialization.

In particular the arrows from degrees one and three are nonzero.
The first row of relations has strictly greater dimension on
$W$ than the presentation, by the two successive row differences
in the table and $17-u-v>0$. Exactness at one therefore makes
the arrow from degree two nonzero as well. Lift the evaluation map
to the actual minimal resolution. After the three-odd-label
specialization there is just the displayed generator for $L$
in each degree on either side, with equal size. The comparison
there is a scalar by equivariance. Inductively its preceding
scalar is nonzero and the corresponding source arrow is nonzero,
so the chain-map identity forces its own scalar to be nonzero.
This detects all the constant comparisons on ordinary labels.

Consequently, in the associated comparison with the actual
complex unshifted, the only remaining constant terms are

* actual resolution shapes with a changed position at least four,
* the projective terms with $\lambda_1\ge19$ shifted by one.

These are the constant comparisons before checking higher Taylor
actions and transport. They do not by themselves give the
six-spinor lift.
