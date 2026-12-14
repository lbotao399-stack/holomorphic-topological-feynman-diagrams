# The exact order of the first angle pole

For [the moving pole on core 64](../../explore/five-d-cs-costello/order-six/cartan/moving.md)
the Laurent series of $R(A)$ starts at $A^{-10}$ **over the
rationals**. The two zero entries before it admit a separate
vanishing proof. Below the graph sum uses the triangle
convention of that calculation.

## A criterion at a metric of corank two

Use the [pole proof](../../explore/five-d-cs-costello/order-six/cartan/poles.md)
with six loops. At a specialization $M_*$ of the cycle metric of
rank four write $K$ for a two-column basis of its kernel. Let $B_0$
have four columns completing this basis, $G=B_0^{\mathsf T}M_*B_0$,
and write $q=dM\,K$. Define
$$
 \mathcal L=\{h:dM(h)K=0\},\qquad
 X_h=B_0^{\mathsf T}dM(h)B_0G^{-1}.
$$
The variations $h$ run over the fifteen core lengths. Suppose the
matrices $X_h$ commute pairwise for $h\in\mathcal L$. Then the
sharp polynomial $P$ of each placement vanishes to order at least
two there, provided the quadratic leading part of the determinant
is nonzero. Without the commutation hypothesis it still vanishes
to order at least one.

To prove this, take a generic line through the specialization with
parameter $z$. In the chosen basis, eliminate the invertible
four-dimensional block by a Schur complement. The two-dimensional
block after elimination vanishes at $z=0$ and has invertible linear
term. Thus $U=\det M$ has order two, and
$$
  M^{-1}=B_0(B_0^{\mathsf T}MB_0)^{-1}B_0^{\mathsf T}
    + K(z)S(z)^{-1}K(z)^{\mathsf T},
\qquad K(0)=K,\quad S(z)^{-1}\text{ has a simple pole.}
$$
Here $S$ is the Schur complement and $K(z)$ is the pair of
columns obtained by subtracting their components in the regular
block. The differential forms are evaluated in the full chart
before restricting their coefficients to the line.

Multiply both holomorphic blocks by $-M$ as in the pole proof.
Apart from $U^{-2}$, choose $a$ singular holomorphic rows and $b$
singular curvature pairs from the second term of this inverse.
Three mark differentials and the velocity slot must all be supplied
by the twelve holomorphic rows. Since $M$ depends only on total
lengths, its differential vanishes on these four slots. Thus
$a\le8$. These singular factors consume $a+2b$ entries of
$dM\,K(z)$. The symmetry of $K(z)^{\mathsf T}dM\,K(z)$ gives
at least one linear relation among the twelve entries, so
$a+2b\le11$. It follows that $a+b\le9$. The polynomial has the
remaining factor $U^5$ of order ten, proving the first vanishing.

Only $(a,b)=(8,1),(7,2)$ can reach nine. For their leading
coefficients the singular slots annihilate $\mathcal L$. This
space has dimension at least four, including the radial vector,
so at least three such directions occur in the fourteen length
slots of a projective section. The regular curvature is proportional
to $dM\,B_0G^{-1}B_0^{\mathsf T}\wedge dM$ at the center.
On $h,k\in\mathcal L$ all blocks involving $K$ vanish. The
remaining block is $(X_hX_k-X_kX_h)G$, zero by hypothesis.
For $(8,1)$ the two regular curvature pairs must accommodate at
least three directions in $\mathcal L$. For $(7,2)$ the single
regular pair must accommodate at least two, because at most one
regular holomorphic slot remains for length variations. In both
cases a pair vanishes. This proves the second vanishing. The
argument precedes polynomial integration in the three fractions.
Choose a projective section with a nonzero fixed length so that
division by its value does not change the orders.

## Specialization and residue

Use the notation $A,D,Q,V,v$ of the moving-pole calculation.
At $A=0$ set the three incident lengths to
$(0,-BC/(1+C),-C)$, edge 11 to $-A_0$ and edge 14 to $BC$.
These are the translated center $\xi=0$ of the tripod. The
determinant is $VQ(\xi_1\xi_2+\xi_2\xi_3+\xi_3\xi_1)$, so
its quadratic part is nonzero. The [script](2026-12-13-cartan-moving.py)
finds a four-dimensional $\mathcal L$ by rational nullspace
calculation and checks all pairwise commutators exactly. The
criterion also passes at the translated centers of the original
one-based controls on cores 49, 50, 56, 59, 61, 62 and 64.

The expansion of $P$ in $A,\xi$ now contains no term of total
degree less than two. The substitution of the translated
coordinates is regular there since $Q(0)=v^2\ne0$. A monomial
$A^d\xi^k$ contributes a first-angle coefficient divisible by
$A^{d+|k|-12}$ in the Laurent series because $a_1=AD/Q$.
Hence there is no pole above order ten.

For the nonzero entries the replay uses a different rule from the
original moving-pole test. It evaluates 123 position nodes for each
of 9,324 settings with $y=21,\ldots,56$ and incident lengths
$8+k_i$ on the 259-point lower set. A grounded conductance
determinant gives $U$ on each setting. In fixed $y$ take forward
differences in the three incident variables. For a Newton basis
term indexed by $m$, form
$$
  2Q^{12-|m|}\prod_{i=1}^3\prod_{j=0}^{m_i-1}
  (AD Z_i-N_i-(8+j)Q),\qquad N=(AD,BD,CQ+AB).
$$
Replace each $Z^k$ by the coefficient $\beta_k$ evaluated from
the earlier full moment rule at unit arms. These factors come from
translating each individual falling factorial. Summing with the
Newton coefficients gives the value of the polynomial
$A^{12}R(A)D^{11}(Q/v^2)^{15/2}$ at this $y$. Interpolate it
by differences at 35 consecutive arguments and check the 36th.
Finally square the relation and solve successively for the Laurent
coefficients with the square root set to one at zero.

All 35 polynomial and twelve Laurent entries agree with the
[original certificate](../../explore/five-d-cs-costello/order-six/cartan/moving.json).
In particular the coefficient of $A^{-10}$ reduces to $20066661$
and the residue to $820492939$ modulo $1000000007$. This proves
both the exact order and the nonzero residue of the angle
coefficient. No period independence follows from this test.

## The consolidated stream

The [alternative treatment of the triangles](../../explore/five-d-cs-costello/order-six/cartan/fold.md)
puts three nonzero sixth-power terms on this core. The replay
checks that placement 2135 is identical and evaluates both
additional placements 2129 and 2132 at the same 9,324 settings
each. The commutator argument depends only on the core metric.
For the consolidated sum the exact pole order remains ten.
The leading coefficient and residue reduce to $204950106$ and
$903796047$, respectively, at the same prime.

~~~sh
python3 -B explore/five-d-cs-costello/order-six/cartan/star.py --rows /tmp/star.jsonl >/dev/null
python3 -B explore/five-d-cs-costello/order-six/cartan/fold.py /tmp/star.jsonl --rows /tmp/fold.jsonl >/dev/null
python3 -B notes/reviews/2026-12-13-cartan-moving.py /tmp/star.jsonl /tmp/fold.jsonl | cmp - notes/reviews/2026-12-13-cartan-moving.json
~~~
