# The five momentum derivatives on the three-space

Use the [six-axis bundle](six-projective.md) at the step with
fresh singleton creation only. Write $E$ for the five-dimensional
space of spatial first derivatives. There are six exterior
singleton columns on $\operatorname{Sym}^2 Z$, each with entries
in $E$, and five relative spinor momenta. The common momentum
drops out since the six squared axis projections sum to zero.

At singleton count $n$ and momentum degree $l$, the spatial
representations of the cohomology sheaf obey the following
bounds. The count $c$ is the subsequent sheaf cohomology degree.
Auxiliary bundles with no action of this differential can be
tensored throughout.
$$
\begin{array}{c|c|c|c|c}
 & c & n &\text{exterior columns before strips}&
       \text{horizontal strips}\\ \hline
 l=0&0,1,2,3 &n\ge0&\text{at most three, total }n&0\\
 l>0&0,1 &n\ge2&\text{at most two, total }n-2&1\\
 l>0&0 &n\ge3&\text{at most three, total }n-3&2
\end{array}
$$
Each horizontal strip is a symmetric momentum factor. In particular
using three exterior columns of total $n$ with two strips at
positive order loses an essential restriction.

## The local equations

A diagonal infinitesimal operator on the six axes has zero creation
part precisely when it preserves the annihilator plane. Indeed the
quadratic form of the operator is then zero on that maximal isotropic
plane. For a nonscalar diagonal operator the plane splits among its
eigenspaces. Equality in the isotropic dimension bound forces all
blocks to be even-dimensional. Thus the rank is five off the loci
of a split pair, four on the open part with one such pair, and
three at a decomposition into three pairs. The split-pair loci
are binary lines, meeting at the triple decompositions.

At the triple decomposition write the other isotropic planes
transverse to the complementary plane as graphs of a skew matrix
with entries $t_{ij}$, $1\le i<j\le3$ (pair labels).
For each pair the two creation vectors can be taken as
$e_i+T_i$ and $\mathrm i(e_i-T_i)$ up to common factors, with
$T_i$ the corresponding column of this matrix. Subtracting the
squares gives the columns $e_i^2+T_i^2$ up to a unit.
Their projections to the three square monomials are invertible
near the triple decomposition. On a coordinate line, with only
one variable $t$ nonzero, the determinant is $1-t^4$. The
excluded points with $t^4=1$ are again triple decompositions,
as the four nonspectator projected axes become two repeated
lines. The point at infinity on the line has a triple chart
as well. Thus these open sets cover the rank-drop loci.

Take these three columns as basis vectors together with the mixed
monomials. Contract the three corresponding momenta by the
elementary polynomial Koszul homotopy. For the remaining pair sums
$P_i$ the creation differential, absorbing a common factor, is
$$
       \sum_{\substack{1\le i<j\le3\\ \mathrm{pair\ labels}}}
             t_{ij}\,X_{ij}\cdot
             (\partial_{P_i}-\partial_{P_j}) .
$$
Here $X_{ij}$ denotes the exterior column of the mixed monomial.
The two independent differences can be ordered cyclically so
that the three differentiation directions sum to zero. The
three-singleton count and the two-momentum order in the reduced
complex are their original counts since the eliminated summands
have both degrees zero. At rank five all momenta contract and
just one singleton column remains.

## The truncations

First compute over the polynomial ring on the three $t$ variables,
then localize at the invertible determinant. Number the three
edges cyclically. Let $n_i$ be the singleton count and $j_i$
the power of the matching parameter on edge $i$. Each difference
$n_i-j_i$ is preserved. Fix the differences, put
$b_i=\max(0,n_i-j_i)$ and discard the parameter monomials.
The resulting complex has precisely the cutoffs $n_i\ge b_i$.
A cutoff above five gives nothing.

Dualize homogeneous spatial factors with the factorial and exterior
pairings, using the transpose convention for the spatial linear
action. Write $A=\operatorname{Sym}E$ and let
$$
 N_b=\operatorname{coker}\big(
       A\otimes\Lambda^{b+1}E\longrightarrow
       A\otimes\Lambda^bE\big)
$$
for the ordinary Koszul deletion. Give each exterior entry degree
one as well. Thus $N_0=\mathbb C$ and $N_b$ is generated in degree
$b$. The truncated complex starting at $b$ resolves $N_b$. The
three-edge complex is the tensor of the three resolutions over
three separate polynomial rings followed by the derived quotient
by the sum of their vector variables. The quotient imposes just
the one relation among the three differentiation directions.
Equivalently it is the homology for the five diagonal linear
forms on $N_{b_1}\otimes N_{b_2}\otimes N_{b_3}$. This follows
by using either free resolution in the double complex.

If any of the three factors is free, the higher homology of
these forms vanishes. Indeed after fixing the other two factors
the sum is a translation of the free polynomial variable.
Use the exact sequences
$$
       0\longrightarrow N_b\longrightarrow
        A\otimes\Lambda^{b-1}E\longrightarrow N_{b-1}
        \longrightarrow0,\qquad b\ge1.
$$
In positive homological degree $d$ they identify the homology
with that in degree $d+b_1+b_2+b_3$ for three constant factors.
The latter is concentrated in internal degree $d+b_1+b_2+b_3$.
Since $d=\sum_i(n_i-b_i)$, no positive momentum degree occurs
there.

In degree zero, inject successively every $N_{b_i}$ with
$b_i>0$ into the displayed free module. The first possible
kernel on diagonal coinvariants is an image of degree-one
homology with this $b_i$ lowered by one, thus in internal
degree $b_1+b_2+b_3$. All later injections are exact because
a free factor remains. At positive momentum degree we have
therefore obtained an embedding into the tensor of
$\Lambda^{b_i-1}E$ for the positive $b_i$ and the polynomial
ring on their vector variables modulo the sum. If their number
is $r$, this leaves $r-1$ horizontal strips. A positive
momentum requires at least two such factors. All singleton
counts are exactly $n_i=b_i$.

For each positive $b_i$ multiplication by its parameter kills
the resulting positive-order cohomology. It lowers the cutoff
without changing the singleton count, which would give positive
homological degree. Hence the terms with three positive cutoffs
are supported at triple points. Those with two are supported
on the lines. For a spatial type absent from the two-cutoff list
the entire positive-order sheaf is supported at points. This
gives the stated bounds on sheaf cohomology. At zero order use
the three remaining exterior columns directly.
