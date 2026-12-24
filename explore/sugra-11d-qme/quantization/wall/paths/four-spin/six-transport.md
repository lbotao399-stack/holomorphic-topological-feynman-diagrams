# The six-spinor term at nine through six vectors

Write $d_S=d_g+d_X$ for gauge variation with abelian spinors and
vector transport. Use $Y'$ after the [three metric substitutions](six-reduced.md),
$C'(6)$ for the corresponding four-spinor term at six vectors,
and $\delta=\beta-\beta_D$ for substitution away from the old
metric slots. In the [symmetric traces](five-source.md) put
$Q=[\Psi,\Psi]/2$ and $F=\partial A$. The marks $E_2,B_3$ contain
two brackets and two first jets, and one bracket and three first
jets, respectively.

## The orders on six spinors

One may take
$$
 Y'_{h<5}=0,\qquad Y'_6=0,\qquad
 d_gY'_5=0,\qquad d_XY'_5=-\delta C'(6).
$$
Here $h$ is the number of vector arguments. The last two identities
hold **before** evaluating the ordinary spinor pairs. With $s,r$
the numbers of old two- and four-form currents $D,C_4$, the list
for $Y'_5$ is
$$
\begin{array}{c|l}
 \text{mark}&(s,r)\\\hline
 [Q,Q,Q,F]_4 &(5,0),(3,1),(1,2)\\
 [Q,Q,Q,F,F,F]_6 &(4,0),(2,1),(0,2)\\
 [Q,Q,Q,F,F,F,F,F]_8 &(3,0),(1,1)\\
 E_2 B_3 &(3,0),(1,1).
\end{array}
$$
Keep arbitrary derivatives on each whole mark and each old current,
including the relative order zero product in the last row.
The equation fixes the source, without selecting a unique primitive.

## The comparison with free marks

In the [shifted three-space complex](six-projective.md) use
$\mathbb D$ for the differential and $\operatorname{ev}$ for
evaluation. Map the four free families above, now with arbitrary
old current counts, into this complex by the
[ordered residues](three-colour.md#the-map-before-taking-gauge-cohomology).
Denote the map by $m$. The source complex has zero gauge
differential. The Lie derivative acts on each entire factor.
Covariance, including the derivatives on the $F$ entries, gives
$\mathbb D m=m d_X$.

The [reduced actual equation](six-reduced.md) gives
$$
 (d_S Y'+\operatorname{ev}m(\delta C'(6)))_{h\le7}=0,\qquad
                         d_X\delta C'(6)=0.
$$
In particular the two copies of $B_3$ in $C'(6)$ vary with
opposite product signs. The four free outputs of that equation
belong to the displayed families. Apply the
[six-spinor comparison](six-cone.md#transport-and-lifting)
through six. This uses the equation at seven. Equivalently,
extend through eight by the [choice at eight](eight-four.md#a-local-choice-through-eight)
and include the ordinary image of $\delta C'(8)$ at eight.
That row is gauge closed and the seventh source is zero.
Thus, retaining the equation through seven, one gets
$$
  Y'=d_S V+\operatorname{ev}\mathcal U,\qquad
                   \mathbb D\mathcal U=-m(\delta C'(6)).
$$
For the through-seven statement here we use the extension.
The metric replacement computation at eight uses
$d_XZ'_7=-\delta P_8$, $Z'_8=C'(7)=0$ as in
[the outgoing equation](three-seven.md#the-outgoing-equation).
It uses no free equality on $Y'_7$.

Use the mapping cone with differential
$$
  (\mathcal U,L)\longmapsto
        (\mathbb D\mathcal U+m(L),-d_X L).
$$
The second position is shifted up by one in the argument count.
We prove that the cocycle $(\mathcal U,\delta C'(6))$ is a
boundary through six. In particular its primitive $(\mathcal V,W)$
gives
$$
 \mathcal U=\mathbb D\mathcal V+m(W),\qquad
                     d_XW=-\delta C'(6).                       \tag{1}
$$
This use of the cone keeps the inhomogeneous equation in the free
coefficients. Surjectivity on the evaluated spinors alone would not
give (1).

## The gauge calculation in the cone

First take the invariant relative quotient on strictly nonlinear
vectors of Taylor excess at most six. Excess is total vector
Taylor order minus strict vector count. Restrict to strict
arguments and project onto linear invariants. This is a chain
map, and excess cannot decrease. Every strict argument costs
at least one unit, so this quotient has no seventh row.
We restore the kernel of the quotient below. This order
matters when a suppressed closure of a path acts on a term
with seven vectors.

Filter by the number of closed currents, suppressing new
closures, then by open spatial order. Transfer derivatives
off the whole single trace or the whole $E_2$ by integration
by parts. On a graded piece the total open momentum is zero:
a transfer to an old current or vector lowers the open order.
The gauge map of the free factors is injective on these graded
groups by the [Cartan tests](three-colour.md). This holds also
for the domain of every shifted source in the cone. Hence only
the cokernel contributes. Old current jets retain their full
action. On the open gauge group the remaining action is linear,
since nonlinear transport reduces the open spatial order.

Use sheaf degree $c$, open letter count $n$, residual spinor
order $\ell$, open spatial degree $N$ and shifted relative order
$k$ as in the [global calculation](six-global.md). At the
required total degree sixteen,
$$
        n=19-h-c-2s-4r,\qquad N=n+\ell,\qquad
            k=\ell+3-c,\qquad N-k=16-h-2s-4r .
$$
All contributions with $N\le6$ are exhausted by the single
traces and $E_2B_3$ at orders zero and one. The dimensions of
the latter at order one are $2,2,1,1,1$ on the five
[listed shapes](six-global.md#detecting-the-relative-derivative).
For $\ell>0$ the [split-line and point calculation](six-local.md)
leaves the following terms.

* At a point $c=0$, $n$ is even and at least twelve. The
  three incident singletons and the relative momenta supply
  two horizontal strips of total length $\ell+3$. The other
  letters form an odd number of exterior triples and
  quintuples, at least three. Here $n\le16$.
* On a line one has $c=0,1$, an odd number of isolated triples
  and quintuples, at most one isolated quintuple, a strip of
  length $\ell+2$ and the binary factor. Its letter count $b$
  is at least nine for $c=0$ by the [section test](free-sections.md).
  At $c=1$ the [small binary list](lattice-sign.md#open-degree-at-most-six)
  gives a single column of height two or four at $b=2,4$,
  and $(2,2,1,1)$ at six. Odd $b\le7$ would require a single
  odd word in the generic binary quotient, excluded by the
  independent even flips of the second rotation. There is
  no singleton there. A type supported at points cannot
  contribute to first sheaf cohomology. At larger $b$ allow
  all products of columns of heights two through five.

At $c=1,n=7,\ell>0$ the line consists of one isolated triple
and the binary two-form. Its bound is exactly the spatial
character of the relative derivatives of $E_2B_3$ at order
$k=\ell+2$. These copies may be subtracted in full. Indeed the
injection has this character at fixed $N,k$ and current data.
When $k=3$, a zero-momentum section at $c=0,n=8$ can coexist.
The subtraction is from the **total** multiplicity. We leave
the whole section bound in place. No assertion about the image
in an individual sheaf summand is required.

At $\ell=0$, $7\le n\le11$, use the [section bounds](six-zero.md)
in degree zero. At eight the only necessary lists of column
heights are $(4,2,2),(4,4),(5,3)$. At nine exclude
$(4,3,1,1),(4,3,2),(4,4,1)$. In positive sheaf degrees the
generic list has at most one singleton column of height at
most five and the other columns have heights two through five.
At $c=1$ add the line torsion with two individual singletons,
one isolated triple or quintuple and the remaining columns of
heights at least two. At this size more isolated odd words
cannot add another possibility beyond the allowed columns.
At $c=1,n=7$ remove $(4,3)$ by the signed ranks
$318-226-92=0$. At $n\ge12$ allow every partition of
$n$ on five rows, including all torsion.

## Transport with differentiated old currents

Through two vectors use the [rank-four and quadratic tests](six-low.md).
These tests apply also in the quotient. Indeed on each separated
coefficient the removed strict excesses above six have zero
transport cohomology in degrees one through three. Filter by
excess and use [generation and the passive calculation](passive.md)
on the resulting linear types of the full coefficient with
all old jets. Their complementary first row is at most nine.
The strict groups in these degrees have only the quadratic
row, of excess at most three. The exact sequence for the
quotient now gives the claim through two. At $3\le h\le6$ use strict degree $j=h,h-3,h-5$
when nonnegative, keeping the linear-field classes. For passive
shape $\mu$ the complementary weight is
$(9-\mu_5,\ldots,9-\mu_1)$. Remove one potential column of
height one or three and one nonempty horizontal strip for
each old two- or four-form, respectively. The input lists
through five are the [quadratic rows](passive.md) with the
[higher fifth weights](fifth.md). For $j=6$ let $\lambda$ be
the strict weight and $P$ its positive size. Retain
$|\lambda|\ge6,\ P-|\lambda|\le6,\ \lambda_1\le9$ and remove
the following ranges by the [six-vector calculation](../twelve/transport.md#six-through-eight-vectors)
and the [third-row test](fourth.md):
$$
 \begin{gathered}
 \lambda_5\ge2,\qquad \lambda_4\ge3,\qquad
     \lambda_2\ge5\ \text{with }P\ge13,\\
 \lambda_3\ge3\quad\text{with}\quad(P\ge13\ \text{or}\ |\lambda|>6).
 \end{gathered}
$$
The [enumeration](six-transport.py) leaves only $j=h$ on
the quadratic row with $r=0$ and $s>0$. For each surviving
open type distinguish one old two-form. Filter by the sum
of Taylor orders on the other $s-1$ forms, whose nonlinear
actions then drop out. In the [labelled complex](labelled/)
write $T_m$ for the closed two-form with $m-1$ extra derivatives
and $K_j^*$ for the quadratic cohomology. At weight $w$ of
the active factors test
$$
 K_{h-1}^*\otimes T_{m+1}\longrightarrow
 K_h^*\otimes T_m\longrightarrow K_{h+1}^*\otimes T_{m-1},
              \qquad m=|w|-h-1,\quad T_0=0 .
$$
These are the first differentials for vector Taylor excess.
Only the middle must be confined to the quadratic row.
An incoming differential here is an actual boundary on that
page, and retaining the quadratic outgoing projection suffices.
All $m\ge1$ occur in the test when allowed: for an initial
quadratic weight $v$ the current adds a horizontal $m$-strip
and one box, hence $m\le9-v_5$ by interlacing.

Here are the [two-prime ranks](six-transport.log) on highest
multiplicity spaces. The line labels give the isolated length
and the binary degree. The point has three triples.
$$
\begin{array}{cccc|l|r|rrr}
 h&c&s&n&\text{support}&\text{weights}&
      \text{incoming}&\text{middle}&\text{outgoing}\\\hline
 3&0&2&12&\text{point}&121&8&322&314\\
 3&0&4&8&\ell=0&467&202&2826&2624\\
 3&1&3&9&\ell=0&10&0&18&18\\
 3&1&3&9&\text{line }(5,2)&70&4&175&171\\
 3&1&3&9&\text{line }(3,4)&101&6&257&251\\
 3&1&4&7&\ell=0&560&340&3732&3392\\
 4&1&3&8&\ell=0&56&0&192&192\\
 4&2&3&7&\ell=0&14&0&24&24\\
 5&0&3&8&\ell=0&102&0&432&432\\
 5&1&3&7&\ell=0&138&0&624&624\\\hline
 \multicolumn{5}{l|}{\text{distinct }(h,w)}&754&340&4548&4208
\end{array}
$$
Every composition is zero and at each weight the two ranks add
to the middle dimension. The quadratic product matrices through
degree six are reconstructed over the rationals and checked on
reduction. The [split projections](labelled/#ranks) therefore
give vanishing in characteristic zero. Symmetrize the primitive
in the old two-forms. Each filtration used above is finite at
fixed spatial order, so this restores all the old current jets.

## Returning to the same coefficient

At the first remaining vector count in the cone the gauge
class is transport closed by the equation at the next count.
Lift a transport primitive by a gauge cocycle one vector
lower. After its subtraction the remaining entry is a gauge
boundary. Subtract its primitive at the current count,
retaining the induced term one vector higher. In the relative quotient this works on each graded term,
including the last one, since there is no higher vector count
than six and the passive middle is absent at six. The current
maps at degrees three through five require at most excess six
on the outgoing side. Thus lift successively through both finite
filtrations **in the quotient**.

Lift the resulting primitive invariantly, extending by zero on
linear arguments, and subtract its full cone differential. In
the kernel of the relative quotient take **true gauge cohomology
first**. At the level of linear types it is a subquotient of the
separated calculation by the finite filtrations. This passage
uses no current rank on an arbitrary subquotient. For strict
excess above six there is no passive middle through six.
With positive linear cohomology only the shifts by three and
five can occur and the same enumeration leaves no position.
Explicitly, restriction to strict arguments and averaging splits
off the invariant relative complex. On its complement the
linear Lie algebra calculation gives just those positive shifts,
since nontrivial finite-dimensional simple modules have zero
cohomology. This remains true at fixed Taylor excess. Filtering
by excess now proves transport vanishing on the true gauge
groups of the kernel. Apply the ascending vector procedure here
with the actual seventh equation. This proves (1) and avoids
assuming that a seventh remainder is separately closed at every
earlier filtration step.

The four free factors all have odd open count. Therefore
$W$ has only $h=1,3,5$ through six. The equations at two
and four are homogeneous. Remove the first two terms by
[the free transport calculation](six-earliest.md).
Subtract the full exceptional differential of $V+\operatorname{ev}
\mathcal V$ and the two evaluated free primitives from the actual
ninth insertion. Their bracket parts have eight spinors and
leave the earlier rows fixed. With $T,T_2,T_3$ the successive
wall derivatives, include $-T,-T_2,-T_3$ on these same primitives
at ten through twelve. The [internal valence bounds](../../twelve.md#vector-counts-and-internal-spinors)
allow only the six-to-four hexagon on the required lower spinor
rows. In particular one must use the changed four-spinor term
at ten. This proves the displayed choice on the simultaneous
solution and leaves the [seventh equation](three-seven.md)
with its actual outgoing eighth row.

~~~sh
python3 -IB six-transport.py 1009 | cmp - six-transport.log
python3 -IB six-transport.py 1013 | cmp - six-transport.log
~~~
