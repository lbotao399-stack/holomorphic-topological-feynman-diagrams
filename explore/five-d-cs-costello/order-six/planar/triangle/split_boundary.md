# A projective formula for the signed leading tail

For the [contracted signed limit](split_tail.md), the extra scale
can be removed by an exact differential. This also removes the
radial scale of the quotient. At order six the largest new integral
therefore has just **four** length coordinates at fixed positions.
The other contributions are even insertions in smaller quotients.
The result concerns the signed tail, with no assertion of a
nonzero leading coefficient. See the [finite evaluation of the
active sum](tail_pfaffian.md) and [exact small sizes](small_tail.md).

## The exact differential

Use the notation of the contraction. Put $P=\bigwedge_i d\rho_i$
in nonroot order, with $P[i\gets\eta]$ replacing the indicated
slot. The degree of $P$ is $h-2$, even. At fixed positions,
$$
\begin{aligned}
 \Phi\Big(\prod_i\rho_i\Big)\Omega
 &=d\mathcal B,\\
 \mathcal B
 &=\tfrac12\Phi\big[A\,dc+(N-l-2)dA\big]\wedge P
  +\sum_{i:n_i>0}\tfrac{n_i}4\Phi\rho_i\,
                     B_i\wedge P[i\gets dA].                  \tag{1}
\end{aligned}
$$
Indeed differentiating $\rho_i$ in the last term gives
$-dA\wedge B_i\wedge P$ after restoring the original slot.
Use $\sum n_i B_i=2d\log\Phi+dl+dc$ and expand to recover
both terms of (1) in the contraction.

Write $p_i=w_i/T$ at every neighbor of the merged vertex, called
the root. Set
$$
 a=A/l^2,\qquad r=\frac{T}{T+D_u+D_v},\qquad
 C_N=2^{N/2+2}\Gamma(N/2+2).
$$
Thus $a$ is twice the oriented area from increments
$p_i(Y_i-Y)$. Integrating $\mathcal B$ in the **last**
variable $g$ gives the following form on the quotient cone,
$$
\begin{aligned}
 \Psi=C_N r^{N/2+2}\Big(\prod_i p_i^{n_i/2}\Big)
 \left[\Big(6-\tfrac32(N+4)(1-r)\Big)aP
 +\sum_{i:n_i>0}\tfrac{n_i}4\rho_i
      P[i\gets 2a\,d\log p_i-da]\right].                    \tag{2}
\end{aligned}
$$
To check, use $A=l^2 a$, $B_i=d\log p_i+d\log l$ and
$dg/g=-d\log l$. With $dg/g$ last, the scalar in the first
bracket before integration is $l+2-N-c/2$ after removing $A$.
The last term gives $l^2 P[i\gets 2a\,d\log p_i-da]$ after
removing its scalar weight. Integrate $e^{-l/(2r)}l^{N/2+2}$
against $dl/l$ from zero to infinity. The mass is
$C_N r^{N/2+2}$ and the mean of $l$ is $(N+4)r$.
Since $\mathcal B$ vanishes at both endpoints in $g$ and
differentiation is valid on compact positive quotient charts by
exponential decay at zero and inverse powers at infinity,
the pushforward of (1) is $d\Psi$. The absolute integrability
of this grouped top form follows already from the contraction.

## Boundary statement

For a fixed labelled quotient support and fixed multiplicities
sum over its compatible quotient disks with their signs.
In (2) of the [contraction](split_tail.md#the-contracted-integral)
we may replace the signed sum of cone integrals by the following
boundary sum at almost every fixed position list.

* Choose a union of support components containing the root,
  called the active set, and an active disk. Take the projective
  section $T=1$ with the radial vector first. Use zero offsets
  in the active nonroot rows. Integrate the active form
  $$
   \boxed{\displaystyle
   C_N\Big(\prod_i p_i^{n_i/2}\Big)
    \left[6aP+
      \sum_{i:n_i>0}\tfrac{n_i}4\rho_i
       P[i\gets 2a\,d\log p_i-da]\right].}                    \tag{3}
  $$
  All data here refer only to the active disk. Multiply by
  its disk sign.
* The other vertices in each active face must be a union of
  whole support components. For each such group multiply by
  its signed sum of ordinary cone integrals of
  $\bigwedge d\rho_i$ with the original positive offsets in that
  triangular face. Empty factors are one. The active size is
  odd and each inserted group even by the degree parity.

Scalar Hermite factors and signs from the contracted formula
remain outside this replacement. In particular (3) has degree
two less than the original even order when every quotient vertex
is active.

## Proof by affine charts on the faces

Use the section $T=R$ for the root total, with $R>0$ now a
number. We first justify the face limits. For fixed multiplicities
expand (2) into products of smooth scalar factors and wedges of
$h-2$ differentials of ratios of linear or affine functions.
The first term chooses one supported outgoing ratio from each
nonroot row. In a replacement term one such row $i$ is omitted
and one root ratio is used instead. This is because $a$ is a
quadratic polynomial in all the $p_j$, including ratios to corners.
The factors are bounded except for the powers at ratio zero.
For each chosen ratio $x$ we can take the one-variable majorant
$x^{b-1}dx$ times a constant, with $b>0$ its outgoing half
multiplicity or $b=1$ for an unsupported ratio in $da$.
Unselected ratios of positive exponent keep those powers.
All these bounds are independent of the positions and of the
positive offsets for this fixed support and multiplicity.

On any affine face of dimension $h-2$ the selected ratios have
at most one regular inverse. Their equations at fixed values are
affine, with a nonsingular coefficient matrix at a regular inverse
by clearing the positive denominators. Singular points give zero
in the corresponding wedge. We can therefore use these selected
values in the open unit cube, setting the integrand to zero when
no positive regular inverse is available. In particular the
majorants just given are integrable. All the face limits below
may be taken by dominated convergence. With a varying affine
right hand side the inverse is affine in that variation at fixed
targets. Signs and strict linear tests stabilize unless identically
tied, in which case the corresponding open face is absent.

### Finite boundaries

Apply Stokes on the cone truncated by $T\le R$ and by
$W\le M$ for the sum $W$ of all quotient lengths, with $M>R$.
Initially require every length to be at least a small positive
constant times $\epsilon$, using generic constants so coincident
lower cuts do not interfere. Let $\epsilon$ decrease to zero.
The upper faces converge on their interiors by the preceding
charts. At the lower cuts any inactive nonroot label forces all
its outgoing ratios to zero at positive offset. If such a ratio
was chosen this is impossible at fixed interior targets, and
otherwise a positive power tends to zero. If the root is inactive
the factor $r^{N/2+2}$ tends to zero. A vanishing support edge
likewise kills any all-active limit.

With all vertices active, if more than one edge disappears,
the generic mean rank on the smaller edge set gives dimension
at most $h-3$, insufficient for the $h-2$ targets. This uses the
[simultaneous genericity](chambers.md#the-oriented-fibers).
The remaining single-edge faces occur in pairs by a legal flip.
The root totals, ratios and $a$ agree on that face, because
the deleted edge is unsupported and its vector contributes zero.
The pullbacks of (2) coincide, with opposite induced orientations
by the [flip rule](join.md#single-edge-faces). Thus these faces
cancel after summing the disks. This reasoning also covers the
one-vertex quotient, where the zero end is inactive.

Now let $M$ tend to infinity with $T\le R$. On $W=M$ the
scaled lengths divided by $M$ leave a nonempty active set
missing the root. Every active nonroot has a selected target
in any nonzero limit. Indeed the only possible omitted row $i$
has $n_i>0$ and then its share to the root tends to zero,
killing $\rho_i$. On $b$ active labels the scaled lengths thus
prescribe $b$ targets with at most $3b-2b-1=b-1$ parameters
by planarity, the mean rank and normalization. This is a null
set. Hence the face $W=M$ gives zero in the limit. We are left
with the integral of (2) on $T=R$, positively oriented by
placing the radial vector first.

### The face at infinity

At fixed targets the lengths on $T=R$ are $R\beta+\gamma$.
An inverse persisting for large $R$ has $\beta\ge0$ and
root total one for $\beta$. Call the labels incident to its
positive entries active. A support edge from an active vertex
to an inactive one would have outgoing ratio tending to zero,
which is impossible in a nonzero contribution by the same
selected or unselected alternatives. Hence the active labels are
a union of components. In a replacement term the omitted label
is necessarily active since it is supported at the root.
A chosen root ratio in that term must be on a positive
$\beta$ edge.

If there are $b$ active labels, their positive leading edges
therefore prescribe $b-1$ independent targets, including the
chosen root ratio in the replacement case. The dimension bound
is at most $b-1$, with equality requiring $3b$ edges. This is a
full active triangulation. At generic targets its solution is
regular by the regular-value theorem on the normalized section.
All other vertices are inserted into its faces. Their incident
edges have $\beta=0$ and positive $\gamma$, with no links
between different faces. They solve precisely their own
offset equations, and each inserted group has all its ratios
selected one per row. As before singular inverses are negligible.

Conversely use any such regular active and inserted solutions.
Take the inserted lengths unchanged, and solve the affine
active equations with these extra incident terms, keeping
$T=R$ and the prescribed ratios. Invertibility of the normalized
system gives a unique bounded correction to $R\beta$,
preserving strict positivity for large $R$. Thus the limiting
charts count exactly the indicated products. The scalar factors
of (2) tend to those of (3) times the inserted weights.
For the signs, place inserted edge and vertex blocks first
as in the [insertion law](offsets.md#passage-to-zero-offsets).
All inserted vertex counts are even, so their differential
blocks, all mean blocks and the single radial slot cross
without extra sign. Disk signs multiply and the inverse
equations have a block triangular derivative, inserted blocks
first, with the active leading block just described. In
particular a replacement at an active label keeps its slot.
This proves the boundary statement.

## Absolute convergence of the active series

Here is a separate estimate for (3). It permits summing the
projective series directly, including with bounded weights
depending on the active disk. Take absolute values of all the
displayed terms of (3) with their Hermite coefficients as in
(2) of the contraction. We prove summability after integrating
the positions, and geometric convergence at almost every fixed
position list.

Let $b$ be the odd active size, let $d_i$ now include the root
degree $N$, and let $G$ be the positive support. Isolate the
trivial term with no edges. On each positive-degree row put
$\lambda_{ij}=n_{ij}/d_i$ on its support. Divide each row
monomial, including the root product, by its unconstrained
simplex maximum $\prod_j\lambda_{ij}^{n_{ij}/2}$, leaving a
normalized function $F_i$ of the shares. Denote these shares by
$P_{ij}$ in this paragraph, with the root using $p_j$.
The [Laplacian inequality](laplace_tail.md#a-linear-loss-in-the-graph-laplacian)
applies at zero offsets as well, by completing the row with
corner weights. In the unit-circumradius triangle it gives
$$
                 \prod_i F_i^{1/2}
           \le e^{-\sum_i |(L_nY)_i|/4}.                       \tag{4}
$$
Use one for a root of degree zero. For other rows
$dF_i=2 F_i^{1/2}d(F_i^{1/2})$. This retains the factor (4)
even in a replacement term with an undifferentiated row.
The simplex variation estimate in the [tail proof](laplace_tail.md#absolute-variation-without-counting-nonlinear-roots)
bounds the remaining one-coordinate integrals on each nonroot
row by constants depending only on $b$. In detail use the
ordinary simplex variables $P_{ij}$, slack $1-\sum_j P_{ij}$,
and total exponent $d_i/4$ in that argument. Identically zero
slack gives zero differential. As in the affine charts above,
the selected ratios including any slack have at most one
regular inverse.

At the root, the scalar $a$ and its partial derivatives with
respect to $p_j$ are bounded uniformly, by the area polynomial.
The first term of (3) thus costs just a constant besides (4).
For a replacement, some $n_i>0$. Write $K$ for the largest
dyadic level of any edge and $k$ for the second largest,
taking $k=0$ for a single edge. We claim a cost at most
$C_b(1+K)2^k$, for a constant depending only on $b$.

Indeed, at $p_j=x$ bound the remaining normalized root factor
$F_{\rm root}^{1/2}$ by
$$
 g(x)=(x/\lambda)^u((1-x)/(1-\lambda))^v,
 \qquad u=n_j/4,\quad v=(N-n_j)/4,\quad \lambda=n_j/N,
$$
using the simplex maximum in the other entries. A factor of
power zero is one. For $u,v>0$, integrate
$g'=(u/x-v/(1-x))g$ up to $\lambda$ and bound $g\le1$:
$$
 u\int_0^1 g(x)\frac{dx}{x}
 \le 1+\min\{u,v\log(1+u/v)\}
         +\min\{v,u\log(1+v/u)\}.                           \tag{5}
$$
For $v=0$ the left side is one. This bounds $n_i\,d\log p_i$
at $j=i$. For the $n_i\,da$ terms use
$(u+v+1)\int g=u\int g(x)dx/x$ when $u>0$ by integrating
$((1-x)g)'$. For $u=0$ the integral of $g$ is $1/(1+v)$.
Since $n_i\le N$, these bounds suffice. In (5) the positive
exponents are at least $1/4$, and $\min(n_j,N-n_j)$ is at
most $b\,2^{k+1}$ by excluding the largest edge on one side
or the other. This proves the claim even when $j$ is a corner.

Combining the extracted simplex maxima with the scalar factors
leaves the bound
$$
 C_b'(1+N)^2
        \prod_{i:d_i>0}d_i^{-1/2}\prod_{e\in G}n_e^{-1/2}.  \tag{6}
$$
For the positive even root degree, use $C_N=2(N+2)N!!$ and
$N!!\le C\sqrt N(N/\exp(1))^{N/2}$. The ratio of the normalized
double factorial at a step of two is
$\exp(1)(N/(N+2))^{(N+1)/2}\le1$. The other factors follow
exactly as in the odd-row calculation of the Laplacian inequality.
An isolated root costs $C_0=4$.

The [dyadic sum](laplace_tail.md#summing-all-levels-including-ties)
now proves the assertion. Replacing the exponential loss there
by (4) costs only a factor four per nonroot spatial integration
within each connected component, by scaling the plane. Use
$H_j=\{e:n_e\ge2^j\}$ for $1\le j\le K$. Before the extra
costs the factor at each level is $2^{-w(H_j)/2}$ with
$w(H)=5v(H)-|H|-4c(H)$, omitting isolated vertices.
The extra costs from (5),(6) are bounded by a constant times
$(1+K)2^{2K+k}$. A single-edge level has $w=5$ and loses at
most $2^2$. A multiple-edge level has $w\ge8$ and loses at
most $2^3$. Hence each level still gains at least $2^{-1/2}$.
There are at most $(K+1)^{|G|}$ assignments of levels to the
fixed support, proving absolute summability. At fixed distinct
positions use instead
$\sum_i |(L_nY)_i|\ge\sum_{ij\in G} n_{ij}|Y_i-Y_j|^2$
by dotting with the unit-disk positions. This gives geometric
convergence in the largest multiplicity.

## Averaging the insertions

For a fixed distinguished pair, the resulting recipe in (2) of
the contraction may now be written using active disks alone.
Sum over odd $1\le b\le h-1$. In the term of size $b$ use the
following replacements.

* Take $b$ labelled quotient vertices, root first. In the
  prefactor of the contraction use $b+1$ in place of $h$,
  including the sign $(-1)^{(b+1)/2+1}$. Sum the active disks
  with their signs and the active multiplicities with their
  factorials as before. Average the integral of (3) at their
  $b$ independent uniform positions.
* Inside that average multiply by
  $$
  \frac{(h-2)!}{(b-1)!}\,2^{h-1-b}
      [z^{h-1-b}]\prod_{f} A(z\Delta_f),                       \tag{7}
  $$
  using active triangular face area fractions $\Delta_f$ and
  the original [even series](README.md).

Indeed after choosing the $b-1$ other active labels, prescribing
$b_f$ remaining positions in each face costs
$(h-1-b)!\prod_f\Delta_f^{b_f}/b_f!$. The remaining Hermite
signs and coefficients factor over these even inserted groups.
Their conditional averages are
$2^{b_f}b_f! A_{b_f}$ by the [chamber law](chambers.md), using
affine invariance of the scalar ratios and orientation.
The choice of labels and the multinomial factors give (7).
The exchanges are justified by the absolute bound just proved
and the absolute Hermite bound on the inserted groups, whose
uniform face averages are independent of triangle shape.
Multiply by $\binom h2$ for all large edges.

## Exact differential checks

The [program](split_boundary.py) tests the seven contracted
assignments from [the split checks](split_tail.md#exact-split-checks)
with $D_u+D_v=1,4,17$ separately. Remove from $d\Psi$ the positive
factor $C_N r^{N/2+2}\prod p_i^{n_i/2}\prod\rho_i$.
One calculation differentiates (2) in every free tangent direction
by first-order rational series, alternating the minors with the
differentiated column omitted. For the scalar factor take half
the logarithmic derivative of its rational square. A second
calculation evaluates the original $\Omega$ of the contraction
with $d\log g$ last, dividing out $l^2$. The result is at most
quadratic in $l$, so use values at zero, one and two, with a
check at three. Integrating uses the moments $1,2rj,4r^2j(j+1)$
with $j=N/2+2$. The [receipt](split_boundary.json) records
the identical normalized coefficients of the two calculations.

~~~sh
python3 -B split_boundary.py | cmp - split_boundary.json
~~~
