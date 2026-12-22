# Two vector slots with four scalar arguments

Let $d_X$ be the divergence-free vector-field differential, acting by the negative Lie derivative on closed two-forms and by negative scalar transport on scalar functions. Use integrated polynomial symbols in five dimensions, with at least one derivative on every vector and holomorphic total derivatives divided out. Use six copies of one arbitrary closed two-form $F$ and four labelled scalar slots, with each scalar differentiated. Count two derivatives for extracting each $F$. At $j$ vector ghosts take $35+j$ derivatives. Then
$$
 H^2(d_X)=0.
$$
The same vanishing holds in degrees zero and one with the same convention. Any permutation symmetry of the scalar slots may be imposed.

## Eliminating one scalar

First allow one scalar without a derivative requirement. Transfer its derivatives to the other slots by parts. This identifies the integrated quotient with point polynomials in the other arguments. Indeed its unrestricted momentum is free and is uniquely eliminated by total conservation. The induced differential is that for vector fields fixing the point, with all linear traceless fields retained. The terms containing the value of the vector field combine into transport of the whole expression, a total derivative by zero divergence. Equivalently the transported scalar test supplies exactly the term removing transport on the output, as in [the Euler coefficient](projection.md#six-current-pairs-and-four-distinguished-scalar-arguments).

Allow the remaining three scalar arguments arbitrary Taylor orders for this point calculation. Positive scalar orders form a direct summand. In fact a field fixing the origin acts trivially on the constant scalar and preserves its positive orders. This also treats any smaller number of remaining arguments by taking some in their constant summands.

Assign weights $2a-2,2a-1,2a$ to the vector, form and scalar Taylor letters of order $a$, respectively. The principal weight $P$ of the point complex is
$$
 P=2(35+j-12)-2j-6=40,
$$
with form count $w=6$. Keep the two gradings separately. The complement of the rank-four open for $F(0)$ has codimension three because its rank-two part is the punctured cone of dimension seven on the Grassmannian of two-planes in five dimensions. The origin is the only further stratum. Support there starts in degree three, since the polynomial terms are free over the constant-form coordinates and the remaining cochain degrees are nonnegative. One can also use the [support calculation](../../curvature-coupling/fourth-order/affine/GLOBAL.md#support-shift) on the smooth rank-two and origin strata without any translation shift. It suffices to obtain vanishing through degree two on the rank-four open.

## The stabilizer of a constant form

Apply the [moving-frame comparison](../../curvature-coupling/fourth-order/affine/RANK4.md) with no constant vector fields and with the three scalar functions transported in the same frame. Explicitly take a determinant-one matrix $G$ depending on $f=F(0)$ with $G^*f=F_*=dy^1\wedge dy^2+dy^3\wedge dy^4$. Work on the indicated frame charts, adjoining a square root of the chart unit and descending by sign averaging. On the target set $F(u)=f$ at every point $u$, substitute
$$
 X(u)=(dG)G^{-1}u+G x(G^{-1}u),
 \qquad A_i(u)=a_i(G^{-1}u)
$$
for the vector and the three scalar functions. Here $d$ in $dG$ is the base de Rham differential and $x$ fixes the origin and preserves $F_*$ and the volume. The scalar formula intertwines the two differentials by the chain rule. The count-preserving part of the filtration in the moving-frame proof is unchanged. Each positive form order is paired with the complementary higher vector orders by the onto map $X_{a+1}\mapsto-d\iota_{X_{a+1}}f$ for $a\ge1$, using spatial $d$ here. Its inverse on a complement uses a horizontal one-form primitive and integration of the divergence in the fifth direction. Linear fields split into orbit and stabilizer directions. Scalar transport adds one vector and so does not affect that comparison. The weight $P+w$ bounds the count of positive form orders and higher vector orders, and the ghost degree bounds the linear fields. This proves the same bounded filtered comparison, also on intersections.

In the reference frame the stabilizer fields are
$$
 x=H(y)+\psi(y)\partial_z ,
$$
where $H$ is a horizontal Hamiltonian vector field vanishing at zero and $\psi(0)=0$. Indeed the horizontal part must preserve the symplectic form and be independent of $z$. Zero divergence then makes the vertical part independent of $z$. The vertical fields are an abelian ideal.

Use the two scalings of the frame comparison. For weight $P+5w$, the form scales by $s^4$ at order zero, and the frame changes by the right factor $\operatorname{diag}(s^{-2}I_4,s^8)$. In stabilizer coordinates horizontal ghosts therefore have weight zero, vertical ghosts weight $-10$, and each vertical derivative of a scalar has weight $10$, with horizontal derivatives weight zero. Let $b$ be the total vertical derivative count on the three scalar arguments, $r$ the number of vertical ghosts. The difference $b-r$ is preserved. The base de Rham factor has weight $70-10(b-r)$. At nonzero weight, contraction by its Euler field divided by that weight is a homotopy. Only
$$
 b=7+r
$$
remains. For weight $P+w=46$ the base contributes zero. If there are $k$ stabilizer ghosts, the number of Taylor derivatives on scalars and ghosts together is $23+k$. Write $h=k-r$ for the number of horizontal Hamiltonian ghosts. Each of them takes one derivative of a Hamiltonian function, so the total horizontal polynomial degree in the scalar functions, the vertical generators and the Hamiltonians is
$$
 23+k-b+h=16+2h .
$$

## Horizontal calculation

Filter by at least $r$ vertical ghosts. The preserving differential is the Hamiltonian action, treating the $r$ vertical slots as scalar functions of positive orders. It preserves the individual vertical derivative orders of the other three scalar slots. The base de Rham complex is a tensor factor, so it suffices to prove vanishing at $h+r\le2$ for this horizontal calculation. The stabilizer calculation separates from the base also at weight zero for the latter, since at fixed $b-r$ and $P+w$ the two gradings of that factor are fixed.

Use relative cochains for the horizontal linear algebra $\mathfrak{sp}_4$. The absolute calculation in this range follows by filtering by slots outside this subalgebra. The first cohomology computation gives the relative terms tensored with trivial-coefficient linear-field cohomology, by complete reducibility at fixed degrees. There are no positive linear-field degrees below three. The nonlinear horizontal Hamiltonians begin at polynomial degree three in $y$.

For the [finite calculation](isotropy.cpp) use $h$ such Hamiltonians, $r$ independent positive scalar functions and three arbitrary scalar functions. The $r$ functions may be treated as labelled before imposing their exterior symmetry. Use horizontal exponential momenta $p_i$ in that order, numbered from zero. The polynomial invariants are products of pairings $[p_i,p_j]$, $i<j$, for the inverse symplectic form. An edge means one such pairing. In particular the source graphs have $8+h$ edges and at most five vertices. Each Hamiltonian has valency at least three, and each of the next $r$ vertices at least one. There are no relations on at most five labels, since every skew matrix of that size has rank at most four and occurs as a pairing matrix. The symplectic invariant theorem gives spanning. On six labels the sole defining relation is the Pfaffian of the generic skew matrix. Indeed its zero set is precisely the rank-at-most-four locus, irreducible by the pairing parametrization and reduced at rank four. The Pfaffian has degree one at each vertex.

A source coefficient alternates in the Hamiltonians. The coefficient on a permuted graph includes the sign from reversing all edges that change their orientation. Take one representative of each orbit unless an automorphism has total sign minus one, in which case the coefficient is zero. For the target, adjoin columns for multiplication by the six-label Pfaffian when there are six labels. Their multipliers are symmetric in the Hamiltonian labels because the Pfaffian is alternating. They have three fewer edges and each valency lower bound is decreased by one, with minimum zero. The Pfaffian columns are independent because the polynomial ring is a domain.

Here is the differential, with an irrelevant common choice of sign for the Poisson bracket. In a target graph choose a Hamiltonian position $i$ and any $j>i$. Use this pair only when the multiplicity of $[p_i,p_j]$ is one. Remove this edge and merge $i$ into $j$. The sign from the Chevalley–Eilenberg differential is $(-1)^{i+1}$. For two Hamiltonians this is $(-1)^{i+j}$ times the sign of moving the returned bracket to position $j-1$ after omitting $i$. The negative action on a scalar has the same sign. The merged momentum is $p_i+p_j$. For every other slot $l$, if the two incident multiplicities at $i,j$ are $a,b'$, multiply by
$$
 \binom{a+b'}{a}\,(-1)^{a\,\mathbf1_{i<l<j}} .
$$
This is the binomial expansion with reversed edge orientations included. No other source can contribute to this coefficient because the Poisson edge supplies one pairing of the two split labels and a source loop cannot occur.

The [ranks modulo 1009](isotropy.log) are as follows. The outgoing rank is the rank after adjoining Pfaffian columns, minus their number. Each rank is a lower bound in characteristic zero. Their sums exhaust each source because the differential squares to zero.

| $h$ | $r$ | Source | Incoming | Outgoing |
|---:|---:|---:|---:|---:|
| 0 | 0 | 45 | 0 | 45 |
| 1 | 0 | 1596 | 45 | 1551 |
| 2 | 0 | 24414 | 1551 | 22863 |
| 0 | 1 | 1242 | 0 | 1242 |
| 1 | 1 | 31954 | 1242 | 30712 |
| 0 | 2 | 21781 | 0 | 21781 |

The two filtrations and the frame comparison give the claimed local vanishing. Čech comparison on the finite cover and the support bound give the result on polynomial jets, with no inverse of $F$ in the primitive.

## Restoring positivity

If the scalar used for integration by parts must also have positive order, use the short exact sequence of single-slot modules positive jets into all jets onto the constant slot. It stays exact modulo total derivatives by the [translation bound](current.md#integration-and-gradient-shifts) at weight $35+5j$. Evaluation on a constant scalar commutes with transport. The potential kernel on cohomology at degree $j$ therefore comes from degree $j-1$ with one fewer scalar. For $(j,\text{scalar slots})=(2,4)$ the successive tests are $(1,3),(0,2)$, where the same point computation applies with unused scalars held constant. This proves the positive version. The same descent works in degrees zero and one with four scalar slots. Finally take the prescribed permutation projections and special-linear invariants, exact at fixed weight and degrees.
