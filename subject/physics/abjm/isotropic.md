# When the gauge sector can be removed

Let the gauge group be a torus with invertible symmetric
Chern–Simons form $\mathsf k$. Use $A,B$ for gauge basis labels
and $i$ for the chiral species. The charge covector is $q_{iA}$.
Suppose every pair of charges has zero inverse pairing,

$$
q_{iA}(\mathsf k^{-1})^{AB}q_{jB}=0\qquad\text{for all }i,j .
$$

Take a polynomial invariant superpotential $W$ without derivatives.
Work in the relative complex of polynomial jets, completed in
$\hbar$. Constant gauge transformations act by ordinary invariants,
and the ghost jets start with the first derivative. This is the
prescription of [Costello, Dimofte and Gaiotto](https://arxiv.org/abs/2005.00083),
§6.2.1, with the bulk transformations of §3.3 in the
[repository's sign convention](../../../explore/physics/3dN2-supercharge/REPORT.md).

**Theorem.** There is a subcomplex of the quantum relative complex
whose inclusion and projection onto the gauge-invariant matter
theory with superpotential $W$ both induce isomorphisms on
cohomology. Both maps respect the marked product. The matter
differential on holomorphic jets is

$$
\mathbf Q\phi^i=0,\qquad
\mathbf Q\psi_i=-\frac{\partial W}{\partial\phi^i},
\qquad [\mathbf Q,\partial]=0 .
$$

In particular for $W=0$ all invariant covariant matter jets are
closed without loop corrections and their products are ordinary
on cohomology. With $W\ne0$ the projection retains the marked
products of the matter theory, including any $W$-dependent graphs.

## Classical coordinates

Write $\alpha_i=q_{iA}\mathbf c^A$ for the ghost acting on species
$i$ and $\beta_i=q_{iA}(\mathsf k^{-1})^{AB}\mathbf B_B$ for the
corresponding even connection coefficient. The interaction is

$$
\mathcal I=
\sum_{\substack{i\\\mathrm{chiral\ species}}}
 \psi_i\alpha_i\phi^i-W(\phi)
+\frac{1}{2}\mathsf k_{AB}\mathbf c^A\partial\mathbf c^B .
$$

For fixed $i$, the one-edge formula gives

$$
\begin{aligned}
Q_0\mathbf c^A&=0,\qquad
Q_0\mathbf B_A=\mathsf k_{AB}\partial\mathbf c^B-
 \sum_{\substack{j\\\mathrm{chiral\ species}}}q_{jA}\psi_j\phi^j,\\
Q_0\phi^i&=\alpha_i\phi^i,\qquad
Q_0\psi_i=-\alpha_i\psi_i-\frac{\partial W}{\partial\phi^i},\\
Q_0\beta_i&=\partial\alpha_i .
\end{aligned}
$$

The last equality uses the inverse pairing. The tree equation
follows from invariance of $W$. A dual letter means $\mathbf B$
or $\psi$. Each vertex has at most one, and a contraction consumes
one. At $n\ge2$ loops the curvature has $n+2$ vertices and $2n+1$
edges, so it is zero. At one loop the real Gaussian is odd.
The [curvature identity](../../foundations/bv/marked/README.md)
therefore applies to this interaction.

Use $\nabla=\partial-\beta_i$ on $\phi^i$ and
$\nabla=\partial+\beta_i$ on $\psi_i$. On products use the total
charge. Gauge invariance makes $\partial W/\partial\phi^i$ of
charge $-q_i$. The derivative of $\alpha_i$ cancels $Q_0\beta_i$
at each application of $\nabla$, giving

$$
\begin{aligned}
Q_0(\nabla^j\phi^i)&=\alpha_i\nabla^j\phi^i,\\
Q_0(\nabla^j\psi_i)&=-\alpha_i\nabla^j\psi_i
                       -\nabla^j\frac{\partial W}{\partial\phi^i}.
\end{aligned}
$$

For an invariant polynomial the undifferentiated ghost terms
cancel. In these coordinates replace all positive ghost jets by

$$
Q_0\partial^j\mathbf B_A
=\mathsf k_{AB}\partial^{j+1}\mathbf c^B
-\partial^j\sum_{\substack{i\\\mathrm{chiral\ species}}}q_{iA}\psi_i\phi^i ,
\qquad j\ge0 .
$$

The change is invertible. Covariant jets differ from ordinary
jets by lower derivatives of the matter fields. The invertible
$\mathsf k$ then recovers every positive ghost jet. The classical
complex is the tensor product of the indicated invariant matter
complex and the free contractible pairs
$(\partial^j\mathbf B_A,Q_0\partial^j\mathbf B_A)$.
For each monomial of positive pair degree the homotopy replacing
the second entry by the first as an odd derivation, divided by
that degree, contracts the pair factor. This homotopy commutes
in the graded sense with the matter differential.

## A subcomplex stable under loops

Keep the invariant covariant matter jets and just the pairs
$(\partial^j\beta_i,\partial^{j+1}\alpha_i)$ for a basis of the
charge span. Complete the $\beta_i$ to a basis of combinations of
$\mathbf B_A$ in the preceding argument. At tree level, deleting
the complementary pairs and then the retained pairs gives two
cohomology isomorphisms.

At positive loop order a nonzero bulk graph here is simple and
has minimum degree two. Parallel edges violate the two-vertex
bound, and deleting a leaf violates the bound on the remaining
edges. For $n>0$ there are $2n+1$ edges and $n+2$ vertices.
Use the following three observations.

1. A Chern–Simons vertex has two ghost legs. Both must be
   contracted. There is no $\mathbf B$ at an interaction vertex.
   In a unary operation the required two edges to the root are
   forbidden. In a binary operation, contractions with the two
   $\beta$ combinations give $q_{iA}(\mathsf k^{-1})^{AB}q_{jB}=0$,
   also with a derivative on either endpoint.
2. At a $\psi_i\alpha_i\phi^i$ vertex a ghost cannot contract
   any $\beta_j$ by the same inverse pairing. Thus both matter
   letters are contracted and just $\alpha_i$ survives. The
   vertex is bivalent and the result contains a **positive**
   ghost jet. To see this last point set the surviving momentum
   at that vertex to zero. Orient the two edges in series. Their
   cycle columns coincide and their currents agree. The form
   then depends on these times only through their sum and its
   differential. The top projective degree is too high, so the
   form vanishes. A holomorphic current word cannot restore that
   missing differential. Hence the kernel is divisible by the
   source of this vertex.
3. No other interaction contains $\mathbf B$. A $W$-only graph
   in a unary operation cannot occur at positive loop order,
   since $W$ vertices do not contract one another and each has
   at most one edge to the root. In a marked product $W$-only
   graphs are exactly those of the matter theory after setting
   the retained pairs to zero.

The same bivalent argument ensures the full relative space is
stable. In it a surviving undifferentiated interaction ghost
would again have to come from a bivalent matter vertex. The
Chern–Simons vertex cannot have a surviving leg in a positive-loop
graph.

It follows that the chosen subspace is stable under $\mathbf Q$
and the marked product. Projection to matter jets, killing
$\beta_i$ and the positive jets of $\alpha_i$, is a chain map
and respects the product. A retained pair in an input cannot
disappear by contraction in a surviving graph. Translation also
commutes with the map, since on a charge-zero product the
connection terms cancel.

The inclusion and projection remain cohomology isomorphisms
over formal series. For either map, the complex of the map
(the mapping cone) has zero cohomology at order zero by the
explicit pair homotopy. Given a closed series in that complex,
remove its leading coefficient by an order-zero primitive times
the corresponding power of $\hbar$. Iterate. The primitives sum
in the complete filtration, proving exactness to all orders.

When $W=0$ there is an additional simplification. In a unary
graph with inputs in the subcomplex all $n+1$ matter vertices
would have degree two. The root would consequently have degree
$2(2n+1)-2(n+1)=2n$, exceeding the $n+1$ available neighbours
for $n\ge2$. Thus even before projection the lifted matter
representatives have no positive-loop differential.

## Control with a nonzero superpotential

Choose four gauge factors with diagonal levels $1,-1,1,-1$.
The first two species have charges $(1,-1,0,0)$ and its negative,
the last two $(0,0,1,-1)$ and its negative. Let
$W=\phi^1\phi^2\phi^3\phi^4$. Then the [Wick replay](product.py)
gives, with the same hatted coefficient as in [the rank-one calculation](README.md),

$$
\begin{aligned}
\widehat Q_2(\psi_1\psi_2\psi_3\phi^3)
 &=-\frac{2}{3}(\partial\alpha_1)(\partial\alpha_3)\phi^3\phi^4\\
 &=Q_0\left(-\frac{2}{3}\beta_1(\partial\alpha_3)\phi^3\phi^4\right).
\end{aligned}
$$

The input has zero total charge. The two ghost derivatives are
independent. The correction is nonzero in the subcomplex and
vanishes after projection. The input itself need not be a tree
cocycle.

## Level shifts supported on matter charges

Let $q$ have the charge rows $q_i$ and let $S$ be any symmetric
matrix on those rows. Then $q\mathsf k^{-1}q^{\mathsf T}=0$ gives

$$
(\mathsf k+q^{\mathsf T}S q)^{-1}
=\mathsf k^{-1}-\mathsf k^{-1}q^{\mathsf T}S q\mathsf k^{-1}.
$$

Multiplication proves the identity, and $q$ times the inverse
is unchanged. This covers the level shifts from integrating out
abelian chirals with either real-mass sign as far as the quadratic
form is concerned. Removing the chirals themselves also changes
the matter complex. For rank-one ABJM the charge row $(1,-1)$
is null for $(k,-k)$ for every $k\ne0$.
