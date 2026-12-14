# Completing prescribed charges

Take a connected holomorphic graph with $n\ge1$ independent cycles,
$H\ge2$ holomorphic directions and $nH+1$ edges. All sources are
real and balanced. A completion keeps the first $k$ prescribed source
columns unchanged and supplies the other $H-k$. Call it successful
if some monomial in the original currents has nonzero integral.
The empty word is allowed.

* For $k=0$ the [strict subgraph inequalities](README.md#why-a-small-support-forces-a-zero)
  are necessary and sufficient. Integer charges with unit conductances
  as a full-rank test point suffice. Each potential coordinate at vertex
  $v$ can be taken from **any** prescribed set of
  $\min(n+1,\deg v)$ distinct integers.
* For $k=1$ the same inequalities and a nonzero prescribed column
  suffice by [variation of the first potential](../../../notes/reviews/2026-12-13-plane-rigidity.md).
  The test point can now depend on that charge.
* For every $k$ the exact decision reduces to one polynomial on a
  finite grid. The free potential grids stay the same. For conductances
  take $1,\ldots,n+1$, or just $1,\ldots,n$ if $k=H$. One conductance
  may be fixed to one. The remaining charges can always be taken integral.
  Already at $k=2$ a unit test alone can miss **every** completion
  of a pair which admits a nonzero integrated second moment.

These are statements about existence. They need no positivity
assumption on the signed volume. Given a successful completion, the
[augmented determinant](../../../notes/reviews/2026-12-13-spatial-cores.md#a-smaller-determinant-insertion)
gives a nonzero original word for that same source at every length
at least $\min(m-1,nr-\binom r2)$, where $r=\min(n,H)$ and $m$
counts distinct cycle outer products $C_e C_e^{\mathsf T}$.
Indeed at full rank the product of the augmented determinant and
the density is strictly positive on an open set and nonnegative
elsewhere. The expansion after conservation has the indicated degree
bound. Padding by a fixed nonzero divergence gives every greater
length. Conversely an identically zero density kills every moment.
The subgraph inequalities ensure absolute convergence. On graphs
failing them we use the identically zero rank obstruction.

## Realizing the strict inequalities at unit conductance

Ground a vertex. Let $B$ be the edge-by-vertex incidence matrix
without the grounded column, $b_e$ the transpose of its row at edge
$e$, $C$ a fundamental cycle matrix and $P$ the matrix of grounded
potentials, with one column per direction. For a set $J$ of edges
the cycle rank is $n_J=|J|-\operatorname{rank} B_J$. Strictness
means $|J|\ge Hn_J+1$ for every nonempty set, with equality on the
whole graph. Necessity follows by restricting the cycle matrix to
the complement of $J$.

At unit conductance the edge currents are $BP$ and the charges are
$B^{\mathsf T}BP$. The all-ones vector is a relation among the
columns $C_e\otimes (BP)_e$, using the row of differences as the
second vector. A second independent relation would rescale the
edge differences to another system of gradients by a nonconstant
list of edge scalars. Indeed $\ker C=\operatorname{im}B$ in each
direction. This is the parallel drawing condition of
[Whiteley, *Some matroids from discrete applied geometry*, Theorem 8.2.2](https://www.researchgate.net/profile/Walter-Whiteley/publication/239568905_Some_matroids_from_discrete_applied_geometry/links/0f317534f23e15589f000000/Some-matroids-from-discrete-applied-geometry.pdf#page=43).
Here is a direct proof in the present edge count.

In the space of linear forms on potentials, give edge $e$ the
subspace of all pairings of $(BP)_e$ with vectors of length $H$.
Its sum over $J$ has dimension
$$
 H\operatorname{rank} B_J\ \ge\ (H-1)|J|+1 .
$$
Choose $H-1$ forms per edge independently, requiring that **at
each edge separately** one further form could be added preserving
independence. For any such single addition the displayed dimensions
ensure that the sum of the spaces in each sublist has dimension
at least the sublist length, counting repeated spaces. This suffices
by induction. A nonempty proper sublist attaining equality can be
solved first, then the remaining list in the quotient by its span.
If none attains equality, choose any nonzero vector in the first
space and work modulo its line. The inequalities persist in both
cases, with the one-space case immediate. To achieve the requirements
simultaneously, multiply one nonzero determinant for each addition,
using common variables for the original forms and independent
variables for the extra ones. This product polynomial is nonzero
and has a rational nonvanishing specialization.

The original forms span a hyperplane since
$(H-1)(nH+1)=H(|V|-1)-1$, where $V$ denotes the vertex set.
A nonzero potential $P$ annihilating them therefore spans the space
of solutions. No edge difference is zero by extendibility at that
edge. Any parallel redrawing annihilates the same forms, so all edge
scalars agree. This gives rank $nH$. A
[second construction](../../../notes/reviews/2026-12-13-universal-frame.md)
instead packs cycle bases for every omission.

## The mixed polynomial

Put $c_e>0$ for conductances, $L=B^{\mathsf T}\operatorname{diag}(c)B$,
$\tau=\det L$ and $A$ for the prescribed grounded charges. Use $P$
now for the free potential columns only and put
$$
 Z=(L^{-1}A,\ P),\qquad
 Q(c,P)=\tau^n\det\left[C_e\otimes (BZ)_e\right]_{e\ne 0}.
$$
Order rows by direction then cycle. The grounded charges of the
completion are $(A,LP)$. The true currents are
$\operatorname{diag}(c)BZ$. Each edge rescaling is invertible, so
a nonzero $Q$ is equivalent to full rank. All signed cofactors in
the voltage matrix agree since its columns sum to zero.

To see polynomiality, introduce $n$ diagonal copies of $L$ above
the determinant and a top right block with column $C_e\otimes b_e$
for each retained edge. Against these new columns on the left
place $-A^{\mathsf T}$ in the corresponding cycle block of the
prescribed rows, in the specified row order. Put zero on the right
of the prescribed rows and on the left of the free rows, leaving
the original free rows in the bottom right. Eliminating the $n$
copies of $L$ gives exactly $Q$ by the Schur determinant formula.
Thus it is homogeneous of degree $n(|V|-1-k)$ in $c$, with
individual degrees at most $n$ since each change of one conductance
has rank one per copy. Each free potential column has degree $n$.
A given vertex coordinate has degree at most $\deg v-1$ by omitting
an incident edge. This last argument also gives the stated unit
grid for $k=0$.

For any proper edge set $J$, let $C_J$ consist of its cycle columns.
There is a joint bound
$$
 \deg_{c_J} Q\le n\operatorname{rank} B_J-
 \max(0,|J|-(H-k)\operatorname{rank} C_J).
$$
Scale the conductances on $J$ by a common positive factor $\lambda$.
The tree determinant grows at most as $\lambda^{\operatorname{rank} B_J}$.
Prescribed drops on $J$ are $O(1/\lambda)$ and all other drops stay
bounded. To see this, conjugate by the inverse square root of the
original grounded Laplacian to get $I+(\lambda-1)T$, with $T$
positive semidefinite. Each transformed incidence vector on $J$
belongs to the image of $T$, where the inverse decays as
$1/\lambda$. Omit an edge outside $J$. In a determinant expansion
at most $(H-k)\operatorname{rank} C_J$ columns from $J$ can use
the free rows, giving the bound for all positive starting points.
For $k=H$ a singleton recovers the individual degree $n-1$ of
[reciprocal reconstruction](../series-fibres/RECIPROCAL.md).

Homogeneity permits fixing one conductance. Iterated univariate
interpolation proves the finite-grid assertion, including failure
when all samples vanish. At an integer sample all free charges are
integral. This argument does not round any prescribed entry.

## Two prescribed charges which evade every unit test

Use edges $(0,2),(2,3),(3,1),(0,4),(4,1),(0,5),(5,1)$ in this order,
ground 5, and take the first charges to be columns 2 and 4 of the
unit Laplacian, numbering from zero. At unit conductance the first
four volume rows have rank two. Use the oriented cycle rows
$(-1,-1,-1,0,0,1,1)$ and $(0,0,0,1,1,-1,-1)$.
For conductances $(a,b,c,d,e,f,g)$ and remaining potential $p$,
the mixed determinant factors as
$$
 -2c(a-b)(d-e)(f+g)(fp_0+gp_1)
 [a(p_0-p_2)+b(p_2-p_3)+2c(p_1-p_3)] .
$$
This attains the individual conductance bound two. Prescribe the
third charge to be one at 2, minus one at 5, zero elsewhere.
Then the fully prescribed determinant is $2c(a-b)(d-e)(f+g)$.
With resistances $t_e=1/c_e$ and cycle determinant
$U=\det(C\operatorname{diag}(t)C^{\mathsf T})=\tau\prod_e t_e$,
the signed radial density $D$ satisfies
$$
 U^5D=2(t_1-t_0)(t_4-t_3)(t_5+t_6).
$$
Indeed $D=Q\prod_e c_e/(\tau^2 U^3)$ by removing the first edge
and dividing its current cofactor by $t_0 U^3$.

Let the three path totals be $R_1,R_2,1$. Normalize their reciprocals
to $(u,v,1-u-v)$ and take fractions $(x,y,1-x-y),(z,1-z)$ and
$(w,1-w)$ in the three paths. The measure on these six coordinates
has signed density
$$
 2v(1-u-v)(y-x)(1-2z).
$$
Here the Jacobian before changing the totals is $R_1^2 R_2$,
the change of totals contributes $(1-u-v)/(u^2v^2)$ and
$U=(1-u-v)/(uv)$. In the first two directions edge 5 has currents
$(1-u-v)(y-x)$ and $(1-u-v)(1-2z)$. Every individual current is
affine in the fractions at fixed totals, so oddness under the two
separate exchanges kills the bare and all first moments. The product
on edge 5 integrates to
$$
 2\frac{1!\,3!}{6!}\frac1{12}\frac13=\frac1{2160}.
$$
The [replay](universal.py) expands both polynomial determinants,
checks 348 signed cofactor identities on six
ladder charts, and gives [all 441 ordered second moments](universal.json).
The [independent calculation](../../../notes/reviews/2026-12-13-theta-charge.md)
checks the full matrix and decides exactly which lists of directions
admit a nonzero moment. Run in this directory with SymPy and python-flint.

~~~sh
python3 -B universal.py | cmp - universal.json
~~~
