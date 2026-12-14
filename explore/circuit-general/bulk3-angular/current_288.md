# The original cube 288 in every current direction

In the [five-loop census](../fiveloop/enum_d3.json) use the
[unit frame and edge signs](README.md#current-and-orientation-conventions).
The [complete tensor](current_288.json) gives all 48 first currents.
At a balanced rational frame on vertices $8,9,10,11$ contract
the three entries on each row against the three source components
at $8,9,10$, then multiply by the fifth power of the source
determinant. These are positive current moments. A first
displacement derivative has the opposite sign.

The following five-channel span holds for **every positive word
length and every ordered list of holomorphic directions** at any
fixed nonsingular rational frame.
$$
      \mathbb Q+\mathbb Q\zeta(3)+\mathbb Q\zeta(5)
           +\mathbb Q\zeta(3)^2+\mathbb Q\zeta(7).
$$

* If the list uses two independent directions, graph 288 suffices.
* A single direction on 288 suffices whenever its four source
  components are neither symmetric nor antisymmetric under
  $(8\,10)(9\,11)$.
* For every list, including any single exceptional direction,
  the two cubes 286 and 288 suffice together.

Here the edges vary independently, with repetitions allowed.
The proof uses rational ranks of coefficient rows and requires
no independence of zeta values. The rank losses below concern
first currents and do not imply exclusions for longer words.

## Seven independent scalar integrations

The [calculation](current_288.py) first reproduces all 2,087
terms of the [bare terminal](bare_288.json) from the 2,497
terms of the original numerator. In both paths $3,8,9,6$ and
$4,10,11,7$, each original term has successive exponents
$(0,4,0)$. The two triples of resistance shares at fixed totals
are independent Dirichlet triples with parameters $(1,5,1)$
by the [chain calculation](chain_omissions.md). For first
currents outside these chains the loads are affine in the shares.
At the means the following integers, divided by seven, give all
three source directions on the four remaining terminals.

| Injection | 3 | 6 | 4 | 7 |
|---|---:|---:|---:|---:|
| 8 | 6 | 1 | -1 | -6 |
| 9 | 1 | 6 | -1 | -6 |
| 10 | 0 | 0 | 5 | -5 |

Eliminate the unsourced stars at 0 and 5 at denominator power
eight. The two created edges $13$ merge. This preserves each
of the unaltered currents on $2\to4$, $2\to6$ and $6\to7$,
because eliminating a star preserves potentials at every
surviving vertex. In particular no parallel share is needed
on our readouts.

On this six-vertex terminal, enumerate all 224 spanning trees.
On each tree the flow through a retained oriented edge equals
the load on the component of its tail after cutting that edge.
It is zero if the edge is absent. Multiply each flow by the
complementary resistance monomial and sum to give the electrical
numerator. Its denominator is the tree-complement polynomial.
The product with the scalar density thus has denominator power
nine. For each exponent $\alpha$ of the terminal Schwinger
measure put $9-\alpha$ at the dual slot, following the
[dual convention](direct_307.md#evaluation). The two three-link
integrations and plane integral then have no residual diagonal.
All simple poles and boundary terms are included in the receipt.

| Slot | Current | Injection | Scalar terms | Plane rows |
|---:|---|---:|---:|---:|
| 15 | $2\to4$ | 8 | 51,565 | 19,292 |
| 16 | $2\to4$ | 9 | 51,404 | 19,292 |
| 17 | $2\to4$ | 10 | 30,920 | 18,856 |
| 18 | $2\to6$ | 8 | 46,949 | 19,532 |
| 19 | $2\to6$ | 9 | 44,224 | 19,532 |
| 20 | $2\to6$ | 10 | 16,758 | 19,006 |
| 33 | $6\to7$ | 8 | 54,446 | 19,118 |

Use the bare integral $K$ and number slots from zero in original
edge-major order. Write $F_i$ for slot $i$. The remaining input
$F_{47}=3K/8$ is the direct $10\to11$ moment by the
[dipole law](../six-loop-source-polynomials/dipole.md#rescaling-a-single-conductance).
The 74 distinct full incidence and symmetry equations have
rank 40 at fixed $K$. Including all eight inputs gives full
rank 48. Each reconstructed entry is tested against every
equation, with [Euler bounds](direct_307.md#exact-signs) used
to certify 33 positive and 15 negative entries.

## Exact directional ranks

Divide out the fixed nonzero determinant factor. Write a balanced
direction at $8,9,10,11$ in the unique form
$$
                  s(1,-1,1,-1)+(x,y,-x,-y).
$$
The five edges with indices $5,7,11,14,15$ are complementary
to a spanning tree. For a nonzero direction the signed sum at
any site of nonzero injection recovers $K$ after division by that
injection. The currents on the tree are then determined by
conservation. Put
$$
 \begin{aligned}
 A&=F_{21}-F_{22}+F_{23}, & B&=F_{45}-F_{46},\\
 C&=x(F_{21}-F_{23})+yF_{22}, &
 D&=x(F_{34}-2F_{35})+yF_{34},\\
 E&=xF_{45}+yF_{46}.
 \end{aligned}
$$
In chord order the first currents are
$$
 C-sA,\quad C+sA,\quad D,\quad
 sB-E+3(s+x)K/8,\quad sB+E+3(s-x)K/8 .
$$
The [coefficient replay](sharp_288.py) checks these equalities
on the three basis directions. Thus the first-current rows
generate precisely $K,sA,sB,C,D,E$.

For clarity, the [determinant receipt](sharp_288.json) uses
the five channels in the displayed order and stores binary
forms of degree $d$ in order $x^d,x^{d-1}y,\ldots,y^d$.
Each coefficient is computed by determinant multilinearity.
A nonsingular matrix of $d+1$ coefficient lists shows that
the corresponding minors cannot all vanish away from $(0,0)$,
since they generate both $x^d$ and $y^d$.

* For $s=0$, the four-row minors of $K,C,D,E$ span all cubics.
  Hence a nonzero antisymmetric direction has rank four.
* For $s\ne0$, the five-row determinants of $K,A,B$ and any
  two of $C,D,E$ span all quadratics. Thus a mixed direction
  has rank five. The same test implies $K,A,B$ are independent,
  giving rank three on the nonzero symmetric line.
* Varying over the antisymmetric plane gives rank five, by
  the five selected rows of $K$ and the six coefficients of
  $C,D,E$ in the receipt. Any plane not contained in the
  antisymmetric plane contains a mixed direction.
  Therefore two independent directions always suffice.
* Let $L$ be the bare row on [cube 286](direct_286.md).
  In the symmetric direction the rows $K,A,B,L$ and edge
  15 of 286 at $(1,-1,1,-1)$ have nonzero determinant.
  For antisymmetric directions take $K,L$ and any three of
  $C,D,E$ and the five chords of 286 in the same direction.
  These five-row determinants span all cubics, proving rank
  five also on the entire exceptional plane for the two cubes.

Finally at any prescribed position of a word one can sum over
its incident edges at a site of nonzero injection, dividing by
the injection. Conservation inserts one pointwise. Applying
this at every position but one realizes each first-current
row from the list as a rational combination of full words.
This proves the lower inclusion in the asserted span. The
[angular theorem](README.md) supplies the upper inclusion.

## Replay

Use the same export directory with `--resume` after interruption.

~~~sh
archive=$(mktemp -d)
python3 -B current_288.py --export "$archive" | cmp - current_288.json
python3 -B sharp_288.py | cmp - sharp_288.json
python3 -B ../../../notes/reviews/2026-12-13-current288.py "$archive" | cmp - ../../../notes/reviews/2026-12-13-current288.json
~~~
