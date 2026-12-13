# Review of the two-derivative tree comparison

I checked the [tree rigidity argument](../../explore/sugra-11d-qme/curvature-coupling/linear/trees.md)
using the [cyclic free comparison](../../explore/sugra-11d-qme/curvature-coupling/linear/symbol.md)
as input. Here are a momentum-ring check, two distinct nonconstant
cubic tests, and an alternative normalization test on commuting
nilpotent parameters.

## Free reduction in each arity

Use ordered inputs first. At zero total momentum in the six
nonholomorphic directions, sum the exterior generators over all
slots in each direction. Contraction of this sum is zero. Keep
the first $n-1$ individual generators as the other basis elements.
Their contractions are independent coordinate variables, so the
Koszul homology is the exterior algebra on the six sums over
the holomorphic momentum ring. The sums are fixed by slot
permutations on the graded tensor product. Expanding their
products indeed gives the corresponding wedge components.

For the density step suppose there are $j$ vector-or-density
slots. If $j<n$, eliminate the holomorphic momentum of a different
slot. The $j$ two-term complexes then have independent variables
and each is injective from its density term. If $j=n$, apply
this first to $n-1$ slots. For each such slot the cokernel
$R^5/Rp$, with $R$ the polynomial ring of its five momenta,
embeds by wedge with $p$ into the free exterior square. Indeed
$p_iT_j=p_jT_i$ implies $T_i=p_i b$ with a common polynomial
$b$, by coprimality. Tensoring these embeddings over the ground
field embeds the coefficients of the last complex into a free
module over all independent momenta. A component of the last
momentum is a nonzero polynomial in that ring. This proves
injectivity also on the last density. No division by a momentum
is required in the quotient. It suffices to do this before
restoring slot symmetries. The quotient itself is symmetric
in the slots.

Let $D$ count the remaining vectors and potentials once and
scalars twice, and $w$ the potentials and scalars once. The
bottom fields have doubled mass $-D-w$ and charge $7D+w$.
With $i$ antiholomorphic and $j$ real exterior sums present
and $h$ holomorphic derivatives, the two equations are
$$
 2h=4+D+w-i-j,\qquad
 2h=7D+w-3i-5j .
$$
Thus $3D=2+i+2j\le9$. At $n\ge3$ equality forces three
letters, the full wedge and no scalar. Since $2h=1+w$ only
the two cubic types in the theorem remain. This is an upper
bound already before the scalar gradient differential.

## A rank-two test without zero holomorphic momenta

Use the standard covector basis $e^i$ and dual vector basis $e_i$.
In both tests take
$$
 p_1=e^1,\qquad p_2=e^2,\qquad p_3=-e^1-e^2
$$
and all other momentum components zero. Use bottom components
on the first two inputs and the ordered top exterior component
on the third. All density and scalar fields vanish.

* For two vectors and one potential take
  $(u_1,u_2,c)=(e_2,e_1,e^1)$. The two vectors are transverse
  on their own inputs. The alternating mixed polynomial from
  the theorem is $1\cdot1-1\cdot0=1$.
* For three potentials take $(c_1,c_2,c_3)=(e^3,e^4,e^5)$.
  The determinant of $(c_1,p_2,c_2,p_3,c_3)$ is $-1$.
  The $-e^2$ term in $p_3$ repeats the second column and
  the other term has four inversions with coefficient $-1$.

On the two normalized polynomials in this order the evaluation
matrix is $\operatorname{diag}(1,-1)$. Both triples consist
of free cycles, and every total derivative vanishes by
conservation. The mixed polynomial comes from pairing the
divergence of a skew vector product with the potential. Its
gradient variation is zero by double divergence. In the pure
case each gradient variation is zero in the integrated
quotient. Thus the upper bound two is attained.

## An independent check of the mixed coefficient

After removing exact cubic terms let $b$ multiply the standard
mixed action. Work over $\mathbb C[u,v]/(u^2,v^2)$ with commuting
parameters. With potentials and density fluctuation zero,
take the only nonzero surface matrix entries to be
$$
 X^{11}=u,\qquad X^{22}=v(z^1-bu y_1).
$$
The divergence vanishes. The two contributions to the
horizontal equation in the second component are $-buv$ and
$buv$. Thus through the full parameter ring this is a source
solution. Higher action terms have vector field of arity at
least three and vanish there.

The restriction of the linear map to symmetric $X$ gives a
nonzero metric coefficient $s$. One can check it on $X^{11}$
by the weight of the repeated upper index. No alternating
component has that weight, so injectivity on zero-momentum
cohomology forces the metric output. The triangular generator
change adding $\theta(v)\theta_t\beta$ on the vector does not
affect this test. Wedging the extra antiholomorphic index into
the slot of a symmetric matrix gives zero.

The [charge and derivative argument](../../explore/sugra-11d-qme/curvature-coupling/walker/local.md#1-restricting-the-tree-map)
at zero potential uses only the gradings and symmetries of the
map. It requires no normalization of the source mixed action.
It gives the metric $2dz^i dy_i-2sX^{ij}dy_i dy_j+dt^2$ with
zero flux, fermions and antifields and the vacuum supersymmetry
ghost. In particular the only possible gravitino antifield
term is a divergence. Since a morphism sends a solution to
a solution, the vacuum has parallel Clifford annihilator.
The two corresponding horizontal fields have commutator
$$
 uv\,s(s-b)\,\partial_{z^2}.
$$
It is vertical, hence zero by involutivity of that annihilator.
The coefficient of $uv$ proves $b=s\ne0$. This argument takes
place before the higher-arity identification and does not
require the physical diffeomorphism-ghost sign.

## Induction and scope

The polynomial contraction on the complement acts on one
slot at a time and commutes with total derivatives. Summing
with graded signs and dividing by the number of complementary
slots contracts the entire part containing such inputs.
Removing this part and later removing differences of two
actions with the same cubic both use generators of arity at
least three. Their Hamiltonian actions raise field arity by
at least one. The operations therefore stabilize at each
arity while keeping finite jet order there.

The mixed rescaling is reciprocal on the canonical partners
and fixes the free action. The [homotopy in the metric test](../../explore/sugra-11d-qme/curvature-coupling/walker/gauge.md)
preserves the tangent pairing **on cohomology**, which is
the input used to compare cubic values. No stronger property
of that homotopy is needed for the canonical splitting.
The [first-order comparison](2026-12-13-flat-variation.md)
still assumes a physical correction with the specified
covariance and cocycle properties. This tree proof by itself
does not construct that correction or a quantum pushforward.

The [recorded finite test](../../explore/sugra-11d-qme/curvature-coupling/linear/trees.py)
also reproduced its [receipt](../../explore/sugra-11d-qme/curvature-coupling/linear/trees.json)
with relation ranks five and eight on six and nine contraction labels.
