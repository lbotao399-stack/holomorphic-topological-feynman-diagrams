# Short-time heat marks in the pure gauge trees

Use one open heat edge $H_L=e^{-L\Delta}$, all other open
edges $P=P_{0,L}$ of the [forward tree construction](forward.md).
Joining two flags on a pure gauge tree gives one cycle. All trees
attached to its vertices supply smooth gauge inputs by the rooted
construction. In this calculation there are no disk vertices.
Let $m$ count the vertices on the cycle itself.

We give the ordered supertraces on the **unshifted** Dolbeault
space, before overall signs, graph multiplicities, couplings or
the shift of the trace. Use multiplication on the left, writing
the input itself for its multiplication operator. For $m\ge3$
the order is
$$
            \operatorname{Str}(A_1P A_2P\cdots P A_m H_L).             \tag{1}
$$
Physical inputs in this formula have scalar bundle factors,
including the zeros of $F$, and act by the adjoint action in
colour. One may polarize with independent graded coefficients,
taking each total $A_i$ odd. Keep those coefficients on the
left of the exterior basis. For fixed $L>0$ each expression
also means the limit from positive lower endpoints on $P$.

* A single vertex gives zero by the colour trace.
* At two vertices the sum of the two orders for an ordinary
  function $f$ and a one-form $\beta$ has limit
  $-\int g^{i\bar j}\partial_i f\,\beta_{\bar j}\,d\nu/18$,
  before colour. The two orders have equal values.
* At three vertices the ordered limit exists. The colour and
  slot sum vanishes by antisymmetry of the cubic adjoint trace.
* At four vertices (1) has precisely its flat limit with three
  holomorphic derivatives, computed below.
* Every larger cycle has limit zero.

All these assertions are continuous for smoothly convergent
inputs, including the tree inputs. In particular an attached
tree with at least one other propagator has zero limit by
smooth convergence to zero. The statements are about the
displayed traces. To insert them into the master equation the
shift and contraction signs of the chosen action must still
be applied.

## Two vertices by exact transport

For $0<a<b\le\infty$ let $W(a,b)$ denote the
[uncut-limit calculation](radial_uv.md) with inputs
$\bar D f,\beta$ and both lines on $[a,b]$. Write
$$
 M(t;a,b)=\operatorname{Str}\left(f H_t\beta P_{a,b}
                                +fP_{a,b}\beta H_t\right).
$$
Taking the trace of the graded commutator of $\bar D$ with
$fP_{a,b}\beta P_{a,b}$ yields
$$
             W(a,b)=M(b;a,b)-M(a;a,b).                                 \tag{2}
$$
Indeed the term with $\bar D\beta$ vanishes by two consecutive
opposite radial contractions across the scalar, as in
[the angular calculation](radial.md#two-point-functional).
The other two terms use $\{\bar D,P_{a,b}\}=H_a-H_b$.
Cyclicity here uses smooth kernels and integration by parts.

Taking $b=\infty$ gives $M(a;a,\infty)=-W(a,\infty)$.
At fixed finite $b$, $M(a;b,\infty)$ tends to zero because the
surviving smooth line vanishes on the diagonal. Strong convergence
of the heat kernel to the identity on smooth joint tests suffices.
Thus (2) at $a\downarrow0$ gives
$$
      M(L;0,L)=W(0,L)-W_*(0,0)
      \longrightarrow
        -\frac1{18}\int g^{i\bar j}\partial_i f\,\beta_{\bar j}\,d\nu
$$
by the [Ward value](ward_pair.md). Convergence of the marked
term at fixed positive $L$ uses a smooth mark and a single
locally integrable line. This argument uses no formal value of
a singular line on its own diagonal.

For equality of the two orders use the frames $g,gR$ of
[the radial calculation](radial.md), in which the line is a
multiple of $\iota_1$. The mark preserves the decomposition into
forms containing the first covector and transverse forms, acting
by a scalar on each by the same common stabilizer. On reversing
the mark, its transverse scalar in degree $q$ equals the scalar
on forms containing the first covector in degree $3-q$, by the
Serre transpose of the heat kernel. This uses the complementary
wedges and the equal volume normalizations in these frames.
In the trace of $fP\beta H$ only the transverse subspace at
the $f$ site contributes, in degree $q=0,1,2$. In $fH\beta P$
use the complementary degree $3-q$. The multiplicity is the
same, $\binom2q$, and the trace sign reversal cancels the
direction reversal of the line. Its scalar magnitude is identical
in degrees $q+1\to q$ and $3-q\to 2-q$. Both calculations
use the first component of $\beta$ at the other point.
This proves equality even before taking limits.

## The heat mark near a point

Here are details of the estimates for (1). Set $\epsilon=\sqrt L$
and use the [affine line formulas](edges_uv.md). For the mark,
the open Laplacian is the metric connection Laplacian in the
normalization of $-\tfrac12\sum_{\mathbb R^6}\partial_a^2$
at the origin, plus **six** on every degree. Indeed in
[the Casimir calculation](spectrum.md#casimir-calculation-with-the-regular-bundles)
the vertical Casimir is three on each open fibre and
$\Delta=\mathcal C+3$. The horizontal sum of negative squares
is the connection Laplacian since horizontal geodesic lifts
differentiate in parallel frames and the generator norms give
the stated flat factor. The connection is the line connection
tensored with the exterior connection.

For distance $r$ smaller than a fixed normal radius, the mark
with respect to real metric volume has leading term
$$
  (2\pi L)^{-3}e^{-r^2/(2L)}\,j^{-1/2}\mathcal T ,                        \tag{3}
$$
where $\mathcal T$ is parallel transport and $j$ the volume ratio
in geodesic coordinates, $j(0)=1$. The next term inside the
Gaussian prefactor is $L$ times a smooth endomorphism between
the two fibres, scalar and common to all degrees at coincidence.
The remainder is bounded by $C L^2$ inside the prefactor plus
$O(L^M)$ outside it for any fixed $M$.

For a proof use parallel frames along geodesics from the source.
Substitution of the Gaussian times $\sum_{i=0}^k L^i T_i$
in the heat equation gives $T_0=j^{-1/2}\mathcal T$ and
$$
 (r\nabla_r+i+\tfrac12r\partial_r\log j)T_i=-\Delta T_{i-1}.
$$
After removing $T_0$ solve by integrating the right side in
that frame at fractional distance $v$ against $v^{i-1}dv$
on $[0,1]$. This gives smooth coefficients. At the origin
the connection matrix in radial gauge vanishes and its first
derivative is skew in the two direction indices, by differentiating
the radial gauge condition twice. Its contracted first derivative
therefore vanishes. Thus $-\Delta T_0$ at the origin is a scalar
common to all degrees by the constant six above. This proves
the assertion for $T_1$. Cut the expansion off inside the normal
radius. Its initial distribution is the identity by Gaussian
normalization. The heat equation error in any fixed derivative
norm of order $a$ is bounded by $C L^{k-3-a}$, since the cutoff
errors are exponentially small. Propagating that error by the
heat semigroup and integrating from zero proves the stated
arbitrary power remainder by choosing $k$ large. More explicitly,
use any fixed product Sobolev norm controlling continuity on
the two-variable space, defined by powers of one plus the sum
of the two positive Laplacians, acting on the dual at the source.
The heat semigroup in the first variable has norm at most one
there. Uniqueness of the difference with zero initial distribution
follows by pairing with each eigenmode. Away from coincidence
the mark is therefore $O(L^M)$ for every $M$.

## Scaling with smooth tests

Use the first point as affine origin, $z_1=0$. All other points
are denoted $z_i$, with $z_i=\epsilon y_i$ after rescaling.
The probability-volume convention of the lines can equivalently
be converted to real metric volume by multiplying every kernel
by $6/\pi^3$. This leaves all traces unchanged. On a small fixed
ball every line $P(z_i,z_{i+1})$ has norm bounded by
$$
 C d_i^{-5}e^{-c d_i^2/L}+C_M L^M,\qquad d_i=|z_i-z_{i+1}|,
$$
from the short-time expansion in the edge calculation, using
$Q_b=\int_0^L K_b\,dt$. Away from coincidence every line is
$O(L^M)$ as well. The $m-1$ ordinary lines form a path.
The product of $d_i^{-5}$ on this path is locally integrable,
by taking the successive differences as variables. Thus terms
with arbitrarily small smooth remainders can be discarded with
arbitrarily high powers even allowing $O(L^{-3})$ from the mark.
Outside a fixed neighbourhood of full coincidence at least one
ordinary edge is separated. The same argument there uses charts
on the short subpaths. At fixed $L>0$ this gives in particular
the ordinary convergence from positive lower cutoffs.

The mark has no phase under simultaneous rotation
$z_i\mapsto e^{i\theta}z_i$, by equivariance and preservation
of degree. Each ordinary line contributes $e^{-i\theta}$.
As in [the unmarked estimates](polygons_uv.md#scales-and-rotations)
average the smooth product of insertion coefficients over
this rotation with factor $e^{-i(m-1)\theta}$. It vanishes
through Taylor order $m-2$. Its term of order $m-1$ is exactly
the **pure holomorphic** Taylor part. The bound on the averaged
test is $C\epsilon^{m-1}(1+\sum |y_i|)^{m-1}$. The Jacobian,
line sizes, mark and test therefore give
$$
       \epsilon^{6(m-1)-5(m-1)-6+(m-1)}=\epsilon^{2m-8}.                 \tag{4}
$$
After extracting this power the bound is a polynomial in the
scaled coordinates times
$\prod_{i<m}|y_{i+1}-y_i|^{-5}e^{-c|y_{i+1}-y_i|^2}$,
which is integrable. This proves vanishing for $m\ge5$ and
reduces $m=4$ to the flat leading term.

## The triangle

For $m=3$ the leading trace vanishes. It has two exterior
covectors in total from the three inserts and two contractions.
The exterior relations imply that a supertrace with fewer than
three of each is zero as in
[the small cycles](polygons_uv.md#kernel-bounds-and-the-two-small-cycles).
The first possible correction costs two powers of $\epsilon$.
We detail its form to determine the effect of colour.

Use the affine basis and remain inside the fixed small ball.
Each line has a common scalar part times the difference
contraction. The first degree-dependent correction to that scalar
is linear in $1-q$ in output degree $q$, because
$R^{1-q}=1+(1-q)(R-1)+O(|R-1|^2)$ and the difference
$Q_1-Q_0$ costs four powers by the [edge proof](edges_uv.md).
In detail $R-1=O(\epsilon^2(1+\sum |y_i|)^2)$, and the
integral of the heat-density difference up to $L$ is bounded
by $C d_i^{-2} e^{-c d_i^2/L}$ plus arbitrary remainders,
from (3) there. Thus a linear correction divided by
$\epsilon^2$ has an integrable dominating bound as in (4) and
has a pointwise scaled limit away from the partial diagonals.
The degree operator is $\sum_j\varepsilon_j\iota_j$, a sum of
one exterior generator followed by one contraction.

Likewise the mark's parallel transport in the fixed affine
basis differs from the identity first at order $\epsilon^2$,
since the connection vanishes at the centre. Its second-order
coefficient consists of a common scalar and a sum of terms
$\varepsilon_i\iota_j$ with coefficients independent of
exterior degree. Indeed it is the linearization of transport
on the underlying three-dimensional space followed by exterior
powers, tensored with a line. The $L T_1$ term of (3) at the
centre is scalar. The smoothness proved there bounds the
remainders after scaling by a polynomial times $\epsilon^3$
inside the Gaussian, apart from arbitrarily small smooth errors.

Only **one** additional exterior generator and contraction can
therefore enter the limit at (4). In the trace all covectors
and contractions must survive when commuted past each other,
since using any pairing leaves fewer than three. Consequently
the two antiholomorphic covectors of the inserts enter solely
by their combined wedge. For total odd inputs the reordering
signs of this step depend only on the positions and the total
degrees, not the individual exterior degrees. In particular
the one extra covector can be moved past the three inserts
to a fixed end with that rule.

The integrated tensor at the centre is $U(3)$ invariant.
It pairs the combined antiholomorphic exterior square with
two holomorphic derivatives. Such a pairing is necessarily
alternating in the derivative indices. Indeed independent
unitary coordinate phases force the same pair of indices
and exchanging their coordinate directions reverses the
exterior sign. Thus terms with two derivatives on the same
insert are zero, and the only possible term has one derivative
on each of $A_2,A_3$. On identical total odd inputs, exchanging
their differentiated coefficients gives a further minus sign.
The two colour labels are therefore paired symmetrically.
Since transpose negates the adjoint matrices in an invariant
orthogonal basis, cyclicity gives
$\operatorname{Tr}_{\rm ad}(abc)=-\operatorname{Tr}_{\rm ad}(acb)$
for three such matrices. Hence the triangle vanishes on the
total field, and hence after polarization with the graded slot
signs. This does not require an ordered triangle with distinct
unpermuted inputs to vanish.

## Box normalization

Write $e_j$ for the unit antiholomorphic covectors at the fixed
centre, and extract their product $[e_1e_2e_3]$ with auxiliary
coefficients to the left. For (1) the ordered answer is
$$
 -\frac1{24\pi^3}\int d\mu\ [e_1e_2e_3]\,
  \sum_{\sigma\in S_3}\operatorname{sgn}(\sigma)
     \operatorname{Tr}_{\rm ad}
       \big(A_1\partial_{\sigma(1)}A_2
               \partial_{\sigma(2)}A_3\partial_{\sigma(3)}A_4\big).       \tag{5}
$$
Here $d\mu=\omega^3/6$ and the derivatives are in centred
unitary coordinates, equivalently the indicated holomorphic
coefficient derivatives in those frames. In the convention
$d^3z\wedge d^3\bar z=8\,d^6z_E$ the numerical coefficient
against the top exterior form is $-1/(192\pi^3)$ with the
displayed order of derivatives and antiholomorphic factors.

For the calculation use edge differences
$\delta_i=z_{i+1}-z_i$ for $i=1,2,3$ in the flat limit.
At ordinary times $t_i\in[0,L]$ the Gaussian factors are the
normalized real kernels with variance $t_i$ in each real
coordinate. The three line densities have the additional factors
$-\iota_{\bar\delta_i}/t_i$. This follows either by applying the
flat $h$ or by multiplying $1/48$ in (3) of the edge calculation
by $6/\pi^3$. The fourth kernel has variance $L$ and closes the
path. Commuting the three contractions to the right costs
$(-1)^{3+2+1}=1$. The sign of three contractions on the top
wedge is minus and the top trace sign is minus. Thus only the
three line signs remain, multiplying the determinant of the
three antiholomorphic differences.

Put $S=L+t_1+t_2+t_3$. The integrated Gaussian density for the
closed path is $(2\pi S)^{-3}$ per fixed starting point.
For a complex coordinate the covariance between conjugate and
ordinary edge differences is
$$
 2\left(\operatorname{diag}(t_i)-\frac{(t_i)(t_i)^t}{S}\right)
$$
by conditioning four independent real increments in each real
coordinate on zero sum. Its determinant is
$8t_1t_2t_3 L/S$. Passing from ordinary differences to
$z_2,z_3,z_4$ multiplies by a triangular matrix of determinant
one. In the Taylor term, pairing the determinant against any
repeated vertex gives zero by repeated columns. With each vertex
once, Gaussian pairing gives the covariance determinant times
the alternating holomorphic derivatives in (5). This is also
seen by independence of the three complex coordinates, since
the three conjugate components there are distinct. All these
integrations are absolutely convergent by the scaled bound
and the positive Gaussian estimates used for it.
The residual scalar is therefore
$$
 -\frac1{\pi^3}\int_{[0,L]^3}\frac{L\,d^3t}{S^4}
  =-\frac{1-3/2+3/3-1/4}{6\pi^3}
  =-\frac1{24\pi^3}.
$$
This proves (5), with all limits continuous under convergence
in the finitely many smooth norms of the tests used above.
