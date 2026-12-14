# Computable kernels and graph amplitudes at every positive length

Use the [global Fubini–Study prescription](README.md), with the
factor two in the Dolbeault Laplacian. In this prescription all
propagator eigenvalues with nonzero kernel are positive integers.
For external fields of finite $SU(4)$ type and prescribed holomorphic
local tensors as in that construction, every tree has a finite
evaluation. A connected graph with $l$ independent cycles needs at
most $l$ unbounded representation labels, each a triple of
nonnegative integers. The sums are absolutely convergent with a
computable exponential remainder. The [polygon calculation](polygons.md)
uses this description for a nonzero family with a loop.

We give the global kernel including the multiplicities of the
Dolbeault factors. No choice of an orthogonal basis of coexact
modes is required.

## Casimir calculation with the regular bundles

Let $G=SU(4)$, $K=S(U(1)\times U(3))$ and identify
$\mathbb P^3=G/K$ at the line of the first unit vector $e_0$.
A section of an equivariant bundle with fibre representation
$\rho$ is a function $f$ satisfying
$f(gk)=\rho(k)^{-1}f(g)$. Use probability Haar measures.
Write $R(M)f(g)$ for the derivative at $g\exp(tM)$, extended
complex linearly. Use indices $1,2,3$ for the other coordinates and
put
$$
 X_i=R(E_{i0}),\qquad \bar X_i=-R(E_{0i}),\qquad
 B_{ij}=E_{ij}-\delta_{ij}E_{00}.
$$
At $[e_0]$ the frame $X_i$ gives the holomorphic affine coordinate
derivatives. The horizontal directions and their conjugates are
the off-diagonal blocks. Differentiation of lifted coefficients
in these directions gives the covariant derivative. Indeed the
unitary motion of a coordinate frame along an off-diagonal
generator has zero connection matrix at the base point. Its
tangent block has vanishing first variation in affine coordinates,
the canonical and line metrics have zero first derivatives there,
and the same assertion at every point follows by translation.

On antiholomorphic exterior powers let $\varepsilon_i$ be exterior
multiplication and $\iota_i$ contraction in the orthonormal frame.
Set $A_{ij}=\varepsilon_i\iota_j$ and write $C_{ij}$ for the
corresponding holomorphic operators. Then
$\bar D=\sum_i\varepsilon_i\bar X_i$ and
$h=-2\sum_j\iota_j X_j$. Since
$[\bar X_i,X_j]=R(B_{ji})=-\rho(B_{ji})$ on sections,
$$
 \Delta=-2\sum_i X_i\bar X_i+
                 2\sum_{ij} A_{ij}\rho(B_{ji}).
$$
Let $\mathcal C$ denote the positive group Casimir for the trace
metric $-\operatorname{Tr}(MN)$ on anti-Hermitian generators.
The horizontal part is $-\sum_i(X_i\bar X_i+\bar X_i X_i)$.
The trace matrix of the vertical $B_{ij}$ is the ordinary matrix
trace form plus the product of the traces on the lower block.
Its inverse subtracts one quarter of the trace pairing of the
scalar coordinates. Hence
$$
 \begin{split}
 \Delta-\mathcal C
 &=2\sum_{ij}A_{ij}\rho(B_{ji})-\sum_i\rho(B_{ii})-\mathcal C_K,\\
 \mathcal C_K
 &=\sum_{ij}\rho(B_{ij})\rho(B_{ji})
                  -\tfrac14\Big(\sum_i\rho(B_{ii})\Big)^2 .
 \end{split}                                                         \tag{1}
$$

On $(p,q)$ forms
$\rho(B_{ij})=A_{ij}-C_{ji}+(q-p)\delta_{ij}$.
For the regular open field in $\mathcal O(-2)$ at degree $q$
it is $A_{ij}+(q-2)\delta_{ij}$.
Indeed a group element $\operatorname{diag}(d,U)$ acts by $U/d$
on the holomorphic tangent and the antiholomorphic cotangent,
and by $d^2$ on the open line. Using
$\sum A_{ii}=q$ and $\sum A_{ij}A_{ji}=q(4-q)$
from the exterior relations gives
$$
 \boxed{\quad
 \Delta=\mathcal C\ \text{on ordinary forms},\qquad
 \Delta=\mathcal C+3\ \text{on the open field}.\quad}                     \tag{2}
$$
For example with $J=\sum A_{ij}C_{ij}$ the three entries on the
right of the first line of (1), before the minus signs, are
$8q-2pq-2J,\ 4(q-p),\ 4(p+q)-2pq-2J$ for ordinary forms,
and $4q,\ 4q-6,\ 3$ for the open bundle.

## Exact summands

Write $\nu=(a,b,c)$ for nonnegative Dynkin labels of $SU(4)$,
with Young diagram $(a+b+c,b+c,c,0)$ of size $p_\nu=a+2b+3c$.
The dimension and Casimir are
$$
 d_\nu=\frac{(a+1)(b+1)(c+1)(a+b+2)(b+c+2)(a+b+c+3)}{12},
$$
$$
 \xi_\nu=\tfrac14(3a^2+4b^2+3c^2+4ab+2ac+4bc+12a+16b+12c).
$$
These are the Weyl dimension and highest-weight formulas.
Equivalently take the pairwise Vandermonde ratio on the four row
lengths shifted by $(3,2,1,0)$ relative to those shifts alone.
For the Casimir take the scalar product of the trace-free row
lengths with themselves plus $(3,1,-1,-3)$ in the second factor.
These conventions give root square two. The centre acts on an
ordinary form by one and on the open line by $-1$ at $i I$,
so the only possible sizes are respectively $0$ and $2$ modulo
four. The numerator of $\xi_\nu$ is congruent to $-p_\nu^2$
modulo four. Thus the allowed eigenvalues
$\lambda_\nu=\xi_\nu$ or $\xi_\nu+3$ are integers.
This subscripted $\lambda_\nu$ is a heat eigenvalue, separate
from the string coupling.

Let $\chi_\nu$ be the corresponding character, computed by the
Schur polynomial of the diagram. With $g$ the output frame
and $u$ the input frame, define
$$
 J_\nu(g,u)=d_\nu\int_K
            \chi_\nu(u k g^{-1})\,\rho(k)^{-1}\,dk.                     \tag{3}
$$
The kernel is relative to probability volume on $G/K$. For
example the isotypical operation on the left regular action
is $d_\nu\int_G\overline{\chi_\nu(v)} f(v^{-1}g)\,dv$.
Setting $v^{-1}g=u k$ gives (3). Character orthogonality and
Peter–Weyl give the full resolution on the equivariant functions,
including all copies of each representation. The corresponding
multiplicity is $\dim\operatorname{Hom}_K(V_\nu,\rho)$, since
evaluation at the identity determines an equivariant map out of
$V_\nu$ and conversely such a map is transported by $g^{-1}$.

The heat summand is $e^{-\lambda_\nu t}J_\nu$. For (1) of
the [propagation rule](README.md#both-edges-and-their-homotopy)
apply the indicated edge factor and on the closed line the
holomorphic exterior derivative on the output. For an integrated
propagator on $[A,B]$ replace $e^{-\lambda_\nu t}$ by
$$
       \frac{e^{-\lambda_\nu A}-e^{-\lambda_\nu B}}{\lambda_\nu}
$$
and apply $h$ at the output before the edge factor.
Terms of eigenvalue zero are absent after these operations.
The holomorphic exterior derivative on the untwisted forms is
$\sum_i dw^i\wedge X_i$ in the moving frame.

## Computing a graph

Contract the external fields and apply the indicated derivatives
of (3) in the local vertices. The frame kernels carry the identity
pairings on fibre components as in (3). To convert a source operator
to a two-output tensor use the inverse pairing also on the input
slot. With a vertex top-form integral expressed against probability
volume this means the inverse of its Serre pairing matrix in the
same frames. In particular the common top normalization in the
real convention $dw\wedge d^3\bar w=8\,d^6w_E$ is
$8\pi^3/6$ per integrated vertex and its reciprocal per converted
edge, in addition to exterior and colour signs. Equivalently one
can keep each pairing as a Serre integral and use (3) directly
as an operator.

All fixed-label operations require finite arithmetic. In the moving
frame the character is a polynomial in the entries of a matrix,
and inverse matrices on the compact group use conjugate transposes.
One explicit formula is the Jacobi–Trudi determinant, with complete
symmetric polynomials read from $1/\det(I-zM)$. Derivatives are
ordinary derivatives on these matrix polynomials. Local vertex
coefficients have finite $G$ type. Indeed a global holomorphic
differential operator of bounded multiorder is a holomorphic
section of a finite bundle of jet tensors on compact $\mathbb P^3$.
The space of such sections is finite dimensional and invariant.
In the moving frame its coefficients are matrix coefficients by
evaluation at the base point. More concretely for the polynomial
chart representatives use the projective coordinates in a frame
$g$ near $[e_0]$ and evaluate the finite jets there. The dependence
on $g$ is rational holomorphic on $SL_4(\mathbb C)$, with no poles
because the tensor is global and all frame changes are regular
on their overlaps. Thus it is regular algebraic there. One can
clear denominators using the chart cover by the four nonzero
entries of the first column and
$\sum_i (g^{-1})_{0i}g_{i0}=1$. This also gives finite degree
bounds for the resulting polynomials. Connections and tensor
operations in moving frames require only finitely many horizontal
derivatives and constant contractions.

Integrate once over $G$ per vertex and once over $K$ per edge
in (3). A polynomial Haar integral is evaluated by taking its
tensor representation in defining and conjugate spaces, solving
the linear equations of invariance under a basis of the Lie
algebra and splitting off the orthogonal complement using the
ordinary tensor inner product. The groups are connected.
Indeed the average fixes every invariant vector, has invariant
range and is self-adjoint, hence is exactly this finite matrix.
For $K$ use $U\mapsto\operatorname{diag}((\det U)^{-1},U)$
on $U(3)$. These steps work over rational complex coefficients
or over the given coefficient field, without a group quadrature.

To see the index bound choose a spanning tree and first fix
the labels on its complement. On any edge of the tree cut the
tree into two pieces. Integrating all frames on one side gives
an intertwiner from that edge label or its dual into the tensor
product of the vertex, external and severed non-tree factors
on that side. This follows by simultaneous left translation of
the frames and invariance of the contractions. Thus the remaining
label belongs to a finite list. An explicit overestimate for its
size is three times the total tensor degree of those factors
on that side in defining and conjugate spaces. Each conjugate
is a third exterior power. If the cut gives the dual label instead,
one can first dualize all factors on that side. Non-tree edges
entirely on one side are contracted there and impose no additional
external degree. In particular the tree evaluation terminates.
For $l$ cycles, summation over the $l$ non-tree triples suffices.

## Absolute remainder

Here is a bound even without exploiting the tree selection rules.
A representation of size $p$ is contained in the $p$-fold tensor
power of the defining module. A right or left derivative in a
matrix direction of operator norm at most one costs a factor
at most $p$ on that tensor power. Hence a differentiated trace
of order $j$ is bounded by $d_\nu(p+1)^j$. In (3) the other
matrix has norm one. Also $d_\nu\le(p+1)^6$, there are at most
$(p+1)^2$ labels of size $p$, and $\lambda_\nu\ge p$.
The integrated time factor is at most $e^{-A p}$ since every
positive eigenvalue is at least one.

For a graph expand the finitely many vertex and edge differential
operators into component terms in the moving frames. Bound each
undifferentiated matrix entry by one, use absolute coefficients
including all fixed normalizations, and sum, giving a computable
constant. Use for $j_e$ the largest number of derivatives on edge
$e$, including $h$ and any closed exterior derivative. Multiply
the constant by one sum per edge,
$$
 \sum_{p\ge0}(p+1)^{14+j_e}e^{-A_e p}.
$$
For a truncation at $p\le M$ on the free edges, sum this bound
over the omitted edges in turn with that edge's sum starting at
$M+1$. Once
$r_e=e^{-A_e}(1+1/(M+2))^{14+j_e}<1$,
that tail is bounded by its first term divided by $1-r_e$.
The other sums are finite applications of
$1+x\,d/dx$ to $(1-x)^{-1}$ at $x=e^{-A_e}$.
This proves absolute convergence of the frame integrals and every
rearrangement above at positive lengths. The estimate does not
extend uniformly to zero length.
