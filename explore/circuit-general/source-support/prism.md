# Two heavy faces of the pentagonal prism

For [core 75](../../../notes/reviews/2026-12-13-source-support-weight.json)
there is an ordinary multiple zeta bound of **weight ten** when
one square and one pentagon have total scalar power at least twice
the level.
This gives complete arithmetic bounds on the bare integral, all
first currents and families of arbitrarily long current words in
the spatial diagrams described below. The general scalar problem
on this core remains open here.

## The scalar criterion

Use level $q$ and strictly convergent positive integer Schwinger
powers on the prism. The powers sum to $6q$. By the
[dual position identity](../zigzag-angular/dual.md#dual-edges)
they are the position powers on the dual, a cycle on vertices
$1,2,3,6,4$ with each vertex also joined to the two hubs $0,5$.
Write $s_i$ for the sum of powers incident to vertex $i$. The
hypothesis, after exchanging the hubs if needed, is
$$
               s_0\ge 2q,\qquad s_i\ge 2q
            \quad\text{for at least one rim vertex }i .
$$

Place vertex 5 at the origin and vertex 0 at a unit vector.
Invert each of the five integrated positions by $x\mapsto x/|x|^2$.
An edge between two nonzero points gives a factor of the inverse
squared radius at each endpoint in the transformed squared
distance. The Jacobian in dimension $2q$ is $|x|^{-4q}$.
Consequently the new spoke from 5 to $i$ has position power
$2q-s_i$. **Include also the power $2q-s_0$ on the hub pair**.
This is a factor of one in the unit chart, and restores the sum
of powers to $6q$. Indeed the sum of the $s_i$ over $i\ne5$ is
$12q-s_5$, and the edges away from 5 have sum $6q-s_5$.

Keep just the positive powers $p_e$ as propagators. A transformed
spoke with exponent $-m_i\le0$ goes into the numerator as
$|x_i|^{2m_i}$. Put $M=\sum_i m_i$, so $\sum p_e=6q+M$.
There is no positive edge between the hubs and at least one
positive rim spoke has been removed.

## Positive moments without subdivergences

For the positive graph introduce conductances $t_e$ and use the
conductance Laplacian $L$ grounded at 5. Put $\tau=\det L$.
The positive graph is connected. If it were disconnected, an
independent translation of a component in the full Gaussian
identity below would give an infinite integral. Fix one positive
time at one and omit its differential. The inverted position
integral, without the original gamma factor, is
$$
 \frac{\Gamma(q)}{\prod_e\Gamma(p_e)}
 \int \prod_e t_e^{p_e-1}\,dt_e
       \tau^{-q}\,\mathbb E\!\left[\prod_{i\ne5}|X_i|^{2m_i}\right].
 \tag{1}
$$
Here the $2q$ real coordinate vectors of the six positions $X$
are independent centered Gaussians of covariance $L^{-1}/2$.

To check the normalization, before Gaussian integration put all
six positions in the integral with measure $d^{2q}X_i/\pi^q$
and exponential $\exp(-\sum_e t_e|X_u-X_v|^2)$. Write $X_0$
as a radius $r$ times a unit vector and scale all other positions
by $r$. Rotate the unit vector to the original direction. Change
every free $t_e$ to $u_e/r^2$. For the fixed edge $f$ put
$u_f=r^2$. The residual radial measure is exactly
$$
 \frac{2}{\Gamma(q)}
 r^{12q-1+2M-2(6q+M-p_f)}\,dr
       =\frac{u_f^{p_f-1}du_f}{\Gamma(q)} .
$$
All times now run independently and their elementary gamma
integrals recover the unit chart. These changes of variables and
interchanges use nonnegative integrands. A positive bridge
is impossible as well. It would split the graph into two parts
connected by a single time. Its integration near zero and infinity
would require opposite strict inequalities for each homogeneous
power of this time.

Every entry of $\tau L^{-1}$ is a polynomial of degree five
with nonnegative coefficients. To see this, divide the sum of
weights of spanning two-forests separating a vertex from ground
by $\tau$, with forest weights given by conductance products.
The result is the diagonal entry of $L^{-1}$ by the determinant
lemma applied to an extra edge to ground. The same reasoning
on an extra edge $ij$ gives the resistance between those vertices.
Polarization gives $(L^{-1})_{ij}$ by retaining the forests where
$i,j$ are together away from ground. This includes the diagonal.
Expansion of each squared norm and Gaussian pairing therefore give
a nonnegative homogeneous polynomial of degree $5M$ divided by
$\tau^M$ in (1). In particular every nonzero monomial converges
individually. Equivalently, one can differentiate $\det(I-L^{-1}\operatorname{diag}(z))^{-q}$
as the joint generating function of the squared norms.

The resulting conductance powers sum to $6(q+M)$ at level
$q+M$. By the same Gaussian identity with no numerator, each
is a scalar position integral on the positive graph with
rational gamma prefactor. Alternatively invert the conductances
to tree-complement variables. The endpoint tests give the
required strict power limits. There are only the following
possibilities for the missing spokes from 5 to the rim.

| Missing | Placements | Positive graph | Weight bound |
|---:|---:|---|---:|
| One | 5 | Dual of 54 | 10 |
| Two, nonadjacent | 5 | Dual of 34 | 9 |
| Two, adjacent | 5 | Changing terminals | 9 |
| Three | 10 | Changing terminals | 8 |
| Four | 5 | Bridge | Excluded |
| Five | 1 | Disconnected | Excluded |

The first two rows use [the ordered reductions](orders.md),
including planar reciprocity for 34. The next two use
[the three-terminal recursion](changing.md). The [receipt](prism.json)
records a relabelling or a recursive witness for each admissible
placement. This proves the scalar criterion.

## Original signed densities

In three holomorphic dimensions replace the shared edge of
a pentagon and square by a three-edge path. Subdivide one other
edge of the pentagon and one other edge of the square once
each. This gives 19 original edges and six loops. Put any balanced
rational sources on the four new vertices only. For a current
factor and a face say that the condition on that factor holds if

* the measured original edge is outside the face, and
* the injecting charge column is supported on the face.

For **each** of the two faces allow at most one factor failing
its condition. Every such integral has weight at most ten. In
particular an arbitrary first current can be multiplied by as
many exterior currents as desired in the dipole direction between
the two vertices on the shared path. Here exterior means outside
both faces. The two exceptions can also occur on different factors
if each satisfies the condition for the other face.

To prove this, consider either of the two faces separately, with
$m$ edges after subdivision. Multiply all those times by $z$.
The cycle determinant $U$ vanishes to order one at zero. Indeed
the face contains exactly one independent cycle, and a spanning
tree can contain all but one of its edges. Electrical currents
are bounded rational functions of $z$ by the spanning-tree
average, hence analytic at zero. A source column supported on
the face gives exterior currents of order at least one. For
example route those charges entirely on the face, giving a trial
energy of order $z$. By energy minimization all exterior currents
go to zero, and analyticity gives the stated order.

If the three source columns are dependent the density vanishes.
Otherwise choose two independent columns supported on the face,
which contains three of the four source vertices. This is a
constant change of basis for the density. At $z=0$ all exterior
currents then lie along the remaining direction. The exterior
cycle columns have rank five, since their annihilator consists
of the single cycle on the face. In the
[volume determinant](README.md#why-a-small-support-forces-a-zero)
omit an exterior edge. Of the remaining columns $18-m$ are
exterior and have rank at most five at zero. Thus this determinant
vanishes to order at least $13-m$.

Write the bare density with denominator $U^9$ and ordinary
resistance powers. The polynomial numerator is the indicated
minor multiplied by $U^6$ and divided by the omitted time,
which is unscaled. For polynomiality write
$Y=F-C^{\mathsf T}M^{-1}C\operatorname{diag}(t) F$
in the [cycle convention](README.md#why-a-small-support-forces-a-zero).
Here $M$ is the six-by-six cycle metric. For each cycle row $r$,
group the three corresponding rows of the volume matrix.
Before omitting the chosen edge they are
$$
 F^{\mathsf T}\operatorname{diag}(C_r)
 -F^{\mathsf T}\operatorname{diag}(t)C^{\mathsf T}M^{-1}
      C\operatorname{diag}(C_r).
$$
Thus the minor is a Schur complement determinant with six copies
of $M$, one for each cycle row. Multiplication by $U^6$ clears
all denominators. The radial null relation makes the resulting
polynomial divisible by the omitted time, by comparing two
cofactors and using coprimality of distinct variables. Hence every
monomial has degree at least $19-m$ in the face times. Indeed the order estimate on
every positive scaling ray forces each lower homogeneous piece
to vanish identically. Passing to Schwinger powers adds one
on each edge, giving a sum at least **19**.

For a length-$j$ word write each current with denominator $U$.
Its polynomial numerator has order at least one in the face
times, or at least two for a factor satisfying the condition.
The marked sum of Schwinger powers on the face is therefore at
least
$$
               19+2j-1=2(9+j) .
$$
For $j=0$ the stronger bound 19 applies. The
[tree expansion](../twistor-wheel-periods/README.md#a-finite-sum-of-individually-convergent-integrals)
gives individually convergent monomials at its higher level.
To pass to level $9+j$, use logarithmic measure on both sides.
If the level drops by $b$ the higher numerator equals the lower
one times $U^b$. On any subset of edge times the minimum total
degree in a product of nonzero polynomials is additive, since
the two lowest homogeneous parts have nonzero product. The
minimum degree of $U$ there is the cycle rank of that subset.
Thus the strict inequality on every proper face passes to the
lower numerator with the same margin. Series integration adds the powers along each chain, preserving both
bounds. The scalar criterion now applies to every surviving term.

## Exact checks

The [replay](prism.py) checks all 120 labelled placements and
finds 100 nonzero volume charts of rank 18. In the other 20,
the three chosen edges meet at one vertex. The three paths from
that vertex to the new sources have just three exits to the
exterior. Taking the full subdivided star as $S$ in
[the local obstruction](subsets.md#two-local-bounds) gives three
supported directions and separation parameter two. The exterior
contains four independent cycles, so rank at most 14 follows.
The chart attains 14 in all 20 cases. For the ten nonzero settings
at shared edge 1 both face valuations attain 19. Each test uses
36 evaluations for the homogeneous numerator of degree 35 and
checks an additional argument. Nonzero charts do not on their
own prove a nonzero bare integral.

For the 25 possible positive graphs the replay also compares all
grounded inverse entries with spanning two-forests and checks
mixed moments by both Gaussian pairings and determinant
coefficients.

~~~sh
python3 -B prism.py | cmp - prism.json
~~~
