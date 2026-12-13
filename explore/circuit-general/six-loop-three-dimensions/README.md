# A complete six-loop kernel on three complex coordinates

The [full subdivision family](general/README.md) gives all 54 types with arbitrary repeated insertions on a fixed edge.

The graph obtained by subdividing nine of the ten edges of the complete graph
on five vertices has nineteen original edges, fourteen vertices, and six loops.
The following calculation evaluates its complete purely holomorphic bare kernel
at a balanced assignment with a nonzero source at every vertex:

$$
\boxed{
K_{\Gamma_I}(\lambda;0)=
-\frac{46031372235801569}{2897001676800000}
-\frac{21786931041551623}{482833612800000}\zeta(3)
+\frac{907083616589}{13412044800}\zeta(5).
}
$$

Here the normalization is the original oriented projective kernel in
[the project conventions](../../../code/htk/CONVENTIONS.md), and $\zeta$ is the
Riemann zeta function. Positive zeta series and integral-test tail bounds give

$$
-\frac{37535291}{125000000000}
\ \le K_{\Gamma_I}(\lambda;0)\le\
-\frac{69753397}{250000000000}<0.
$$

There are no unevaluated resistance integrals in this value.
The [coefficient certificate](fixture.json) records all original edges and
source vectors, the full reconstructed numerator, and the scalar-table input.
The [source formula](source_weights.py) integrates the same graph for every
source assignment in the family stated below, including singular old source
frames and vanishing inserted charges.

## Original graph and sources

Start from the three-edge-path subdivision of the complete graph used in the
[six-loop two-coordinate calculation](../six-loop-source-polynomials/README.md).
Its thirteen oriented edges, in their original order, are

$$
(0,5),(5,1),(0,2),(0,3),(0,4),(1,6),(6,2),
(1,3),(1,4),(2,7),(7,3),(2,4),(3,4).
$$

The selected cotree consists of original slots $2,3,4,7,8,11$, with zero-based
numbering. In the complete-graph edge order these are
$02,03,04,13,14,24$. Their complement is a spanning tree: it retains all six
segments of the three subdivided edges and the unsplit edge $34$.

Move the old root $7$ to $13$. Insert vertices $7,\ldots,12$ on the selected
edges, keep the first segment in its old edge slot, and append the second
segments in cotree order. The nineteen original child edges are

$$
\begin{gathered}
(0,5),(5,1),(0,7),(0,8),(0,9),(1,6),(6,2),\
(1,10),(1,11),(2,13),(13,3),(2,12),(3,4),\
(7,2),(8,3),(9,4),(10,3),(11,4),(12,4).
\end{gathered}
$$

For the boxed value the sources on vertices $0,\ldots,6$ are

$$
(-1,3,0),\ (-1,-2,0),\ (1,3,0),\ (0,-2,0),\
(3,0,0),\ (1,-1,0),\ (0,-3,0).
$$

Each of vertices $7,\ldots,12$ carries $(0,0,1)$, and vertex $13$ carries
$(-3,2,-6)$. Their sum is zero.

## The complete source family

All eight old two-coordinate sources are arbitrary balanced rational vectors.
The source at each inserted vertex is an arbitrary multiple of the third
coordinate vector. All seven old nonroot third-coordinate sources are
arbitrary; conservation fixes the third component at the root. None of these
old third-coordinate sources affects the bare kernel. The six inserted
third components multiply the displayed integration functional through their
product. A common invertible change of the three holomorphic source
coordinates multiplies the answer by the sixth power of its determinant.
Thus the inserted sources may lie on any common line after such a change.

The first two components of the inserted sources are zero in the declared
coordinate frame. This calculation does not assert the unrestricted polynomial
for six independently directed inserted sources.

To see the exact dependence, use the parent's original cycle matrix $C$,
Kirchhoff polynomial $U$, current one-forms $\psi_r^i$, and projective form
$\Omega_\Gamma$ as in the linked conventions. For a selected edge split its
time into $(1-x_e)t_e$ and $x_e t_e$. Its old-coordinate currents coincide on
the two segments. In the third coordinate their difference is precisely the
source at the inserted vertex. Consequently the part of the third-coordinate
source form involving $dx_e$ is

$$
C_{re}t_e\lambda_{\mathrm{inserted}(e)}^3\,dx_e.
$$

The twelve old source one-forms already fill the twelve directions of the
parent projective domain. Their exterior product with any additional old-time
one-form is zero. The six remaining factors therefore give

$$
\det(C_I)
\prod_{e\in I}t_e\lambda_{\mathrm{inserted}(e)}^3
\bigwedge_{e\in I}dx_e.
$$

This argument retains every old third-component source before taking the
exterior product. The new holomorphic direction adds one factor $U^{-1}$.
The original cycle minor is $\det(C_I)=-1$; the remaining orientation factor
in the [cotree calculation](../../ht-families/dimension_raise.md) is
$(-1)^{6(2+1)}=1$. Integrating all six unit intervals gives

$$
K_{\Gamma_I}(\lambda;0)
=-\left(\prod_{v=7}^{12}\lambda_v^3\right)
\int_\Gamma
\frac{t_2t_3t_4t_7t_8t_{11}}{U}\,\Omega_\Gamma.
$$

The factor multiplying $\Omega_\Gamma$ in absolute value is at most one:
its numerator is a single spanning-tree-complement monomial of $U$.
Absolute convergence of the full parent density therefore proves absolute
convergence of this child integral. The child satisfies every original
admissibility inequality; the independent check enumerates all 16,369 vertex
subsets with at least two vertices.

## Finite scalar integration

The complete parent reciprocal polynomial has 459,743 nonzero coefficients
on its 683,834-node interpolation grid. Its cleared denominator is 216,000.
The coefficient bound has 197 binary digits and the product of seven distinct
reconstruction primes has 217 binary digits, exceeding twice that bound.
The reconstructed coefficient hash agrees with the archived two-coordinate
parent calculation before any new integration is performed.

In the original complete-graph edge order, let $\beta_c$ be a reciprocal
monomial exponent and $L_c$ its original parent chain length. The scalar powers
for the nineteen-edge child are

$$
\alpha_c=5-\beta_c+L_c+\mathbf1_{c\in\{02,03,04,13,14,24\}},
\qquad q=9,\qquad\sum_c\alpha_c=54.
$$

Every nonzero scalar monomial obeys $1\le\alpha_c\le8$. Its triangle powers
sum to more than $9$ and its four-vertex complete-subgraph powers sum to more
than $27$. Thus the individual scalar integrations are absolutely convergent
before cancellation. Contracting all coefficients with the complete
[level-nine table](../k5/tables/K5_q9.json) leaves 7,385 nonzero orbit sums and
gives the boxed value with the original orientation sign.

The source-independent integration weights provide a second finite
calculation: they act directly on the original source-dependent determinant
at the interpolation nodes. Their moment equations reproduce every monomial
functional in all three channels. They therefore give the full polynomial
in all seven independent old two-coordinate source vectors, rather than a fit
to the displayed source assignment. The six new charges and seven arbitrary
old third components are covered by the preceding exact exterior-product
identity.

## Independent original-graph checks

[`geometric_checks.py`](geometric_checks.py) solves the grounded Laplacian on
all fourteen original vertices. It computes the eighteen-by-eighteen current
cofactor with each of the nineteen choices of omitted edge. This calculation
does not use series elimination or the compressed parent sampler.

Twenty-four complete densities cover two independent parent source
assignments, two nonuniform resistance assignments, two sets of subdivision
fractions, nonzero old third components, signed rational inserted charges,
and a zero-charge case. Every value equals the full cotree formula.
The check also retains all original vertex and cycle current equations,
verifies 912 old-component current comparisons, checks a change of source
frame with determinant two, and includes a dependent old source frame.
In total it evaluates 513 original child cofactors.

Run from the repository root:

~~~sh
python3 explore/circuit-general/six-loop-three-dimensions/fixture.py
python3 explore/circuit-general/six-loop-three-dimensions/geometric_checks.py
python3 explore/circuit-general/six-loop-three-dimensions/source_weights.py
python3 explore/circuit-general/six-loop-three-dimensions/source_evaluator.py explore/circuit-general/six-loop-three-dimensions/sources.json --output explore/circuit-general/six-loop-three-dimensions/source_evaluation.json
~~~

The fixture can be reconstructed from the original source currents using
`fixture.py --recompute --threads 2`. A `--checkpoint` directory stores
verified modular coefficients outside the tracked result. The runtime needs
Python, NumPy, SymPy, NetworkX, python-flint, and a C++17 compiler.

This result supplies an explicit nonzero six-loop bulk kernel in three
holomorphic dimensions, with a finite source polynomial on the declared
family. General six-loop primitive cores, all independent inserted-source
directions, and the full first-current tensor remain open.
