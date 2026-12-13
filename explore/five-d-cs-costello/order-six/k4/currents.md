# Original current moments on the twelve tetrahedral contacts

For a fixed graph and an ordered list of holomorphic coordinate indices,
vary the original edge at each position, allowing repetitions. Use the
geometric kernel at zero displacement with the marked current product,
before heat and Wick factors. The following dimensions over the rationals
hold for **every** such list, varying the balanced rational momenta.

| Original graphs | Empty list | Length one | Each length at least two |
|---|---:|---:|---:|
| 3, 4, 5, 7 | 2 | 2 | 2 |
| 8, 9 | 1 | 2 | 2 |
| 6, 10, 55, 56, 57, 58 | 1 | 1 | 2 |

Each dimension two means the whole space
$\mathbb Q\pi^3+\mathbb Q\pi^5$. For positive length the same table
already holds at the single assignment
$((2,1),(1,-1),(-1,3),(-2,-3))$ in vertex order $10,11,12,13$.
[Exact values and rank certificates](verified.json)

## All nineteen currents

Use the [positive chart](original.md). For a directed block let $P$ be
the sum of its internal injections, $Y$ its entering current, and $O$
the shift for which the voltage drop is $R(Y+O)$ at effective
resistance $R$. The exit current is $Y+P$. On a chain, $O$ is the sum
of each injection times its tail fraction. Advance through its segments
adding the injections in order. On a layer with left and right shifts
$O_L,O_R$, the left current $Z$ and parent shift are
$$
 Z=u(Y+O_L+O_R)-O_L,\qquad O=x(O_L+O_R)+sP.
$$
Indeed $(Z+O_L)/u=(Y-Z+O_R)/(1-u)$. Add the two lead drops to the
common parallel voltage to obtain the second identity. Reverse signs
for segments whose original direction is opposite the traversal.

On the tetrahedron put injection $O$ at the near vertex and $P-O$ at
the far vertex of each block, adding them at shared vertices.
The tetrahedral current through the block is $Y+O$.
For each of the sixteen spanning trees give its flow weight equal to
the product of the three resistances outside it. On a tree edge its
flow is the sum of injections on the initial side of the cut, zero
on omitted edges. Divide the weighted sum by the sum of the weights,
the tetrahedral polynomial $U$. This solves conservation and the cycle
voltage equations. The [lift](currents.py) checks those equations on
all four triangles identically. Since each lift is affine in the entering
current it can be done separately on each tree before taking this average.

Thus one original current has denominator $U$, with a numerator polynomial
in the local variables times tree-complement monomials. A word of length
$w$ shifts the level of the [scalar integral](period.md) from $q$ to $q+w$.
Each resistance exponent increases by its number of omissions among
the $w$ trees. On every edge subset a tree omits at least the cycle
rank, so the strict scalar inequalities persist. The exceptional
half-integral edge is unchanged. Local polynomial factors only increase
the powers of the original simplex variables.

## A second integration of the local coordinates

[The moment replay](verify_assembly.py) uses the [same rational
wedge](base.py) and [tetrahedral scalar formula](period.py). It sums
the tetrahedral periods first. It then expands the entire lead shift
by a multinomial and integrates the tails on the two triangles. This
checks the beta factors independently of the recursive lead integration
in [the bare calculation](integrate.py).

For an arm of depth $k$ let $X=\prod_i x_i$ and
$S=\sum_i s_i\prod_{j<i}x_j$ in the [local orientation](local.md).
Use tail fractions $m,n$ on this arm. The two offset powers in one
core term are $p,h$. Their arguments are $X(m-n),S+Xn$ on the first
arm. On the second they are $cX(m-n),-S+X(d(m-n)-n)$ in the normalized
source frame with third momentum $(c,d)$. On the second arm the
determinant factors also supply $c^2$ after the orientation signs.
The overall rational multiplier is $1/8$.

The restored arm weight before the offset powers contains $(m-n)^k$.
With layers numbered from one, the resistance factors
$\prod_i\sqrt{h_i}\,b_i u_i^2 X_{i+1}$ of the local calculation give
the core factor $R^{k/2}$ and the local powers
$$
 \prod_{i=1}^k x_i^{(k+i-1)/2}u_i^{3/2}(1-u_i)^{(k-i-1)/2}.
$$
Here $h_i$ is the sum of the two parallel path resistances,
$b_i=\prod_{j<i}(1-u_j)$ and $X_{i+1}=\prod_{j>i}x_j$.
With one source on each last path, multiply also by $-(1-u_k)/u_k$.
For example the unmarked $u_i$ integrals at $k-i+1=1,2,3$ give
$3\pi/8,2/5,\pi/16$. The split replaces the first by $-\pi/8$.

For a monomial of an inserted word write $a_i,b'_i,c_i$ for its
additional powers of $x_i,s_i,u_i$. Distribute the second offset power
$h$ among the $k$ lead terms and the endpoint with multiplicities
$r_1,\ldots,r_{k+1}$ and coefficient $h!/\prod r_i!$. The resulting
powers of $x_i,s_i$ are
$$
 A_i=(k+i-1)/2+p+a_i+\sum_{j>i}r_j,\qquad B_i=b'_i+r_i.
$$
Their integral is $\Gamma(A_i+1)\Gamma(B_i+1)/\Gamma(A_i+B_i+3)$.
The $u_i$ integral is the beta function
$\mathrm B(5/2+c_i,(k-i+1)/2)$, replaced at the split by
$-\mathrm B(3/2+c_k,3/2)$. There are exactly two factors of $\pi$
across the arms. For the second endpoint expand its $r_{k+1}$ powers
by choosing $j$ occurrences of $d(m-n)$. The total sign from the second
offset is $(-1)^{h-j}$. Including all insertion powers, integrate each
remaining tail term by
$$
 \int_{0<n<m<1}(m-n)^a m^b n^c\,dm\,dn
 =\frac{\mathrm B(c+1,a+1)}{a+b+c+2}.
$$
For the full square add $(-1)^a$ times the same expression with
$b,c$ exchanged. These are rational. All beta parameters in the bare
expansion are checked positive. The shifts above preserve this property.
Multiplying by the scalar channels $\pi,\pi^3$ proves the upper bound.

## Exact rank tests

For the four balanced input vectors in order, denote the determinant of
slots $i,j$ by $[i,j]$ with indices starting at zero. The normalized
monomial $c^a d^b$ including the frame factor evaluates as
$[0,1]^{6-a-b}[3,2]^a[0,2]^b$. Thus the formula includes the locus
$[0,1]=0$ by polynomiality. All [bare polynomials](kernels.json)
are recovered coefficient by coefficient. On graphs 3, 4, 5, 7 the
assignments 0213 and 0231 of the [determining inputs](original.md)
give independent coefficient pairs. On graph 3 their determinant is
$$
 -\frac{134492933}{60365548189900800000000}.
$$
On the other eight graphs the only bare minor product is
$[0,1]^3[3,2]^3$. On graphs 6, 10 and 55–58 the replay integrates
every coefficient of each original first current, keeping the three
independent source slots formal. Each result equals the bare kernel
times a rational linear combination of these sources. The archived
first ratios give those three coefficients in original edge order.
The integrated coefficients obey conservation at each vertex.

At the fixed assignment above take original edge 15, counting from
zero in the expanded chain list. On graphs 3, 4, 5, 7, 8, 9 each
of its two first moments is independent of the bare kernel. On the
other graphs each of its three coordinate products of length two is
independent of the bare kernel. All thirty nonzero determinants are
in the archive. For example on graph 6 the bare and first-coordinate
square have respective pairs
$$
 \left(\frac{5049}{3920000},-\frac{81}{627200}\right),\qquad
 \left(\frac{13909239}{49329280000},-\frac{1787103}{63141478400}\right)
$$
with determinant $-395847/9900583813120000$.

For either prescribed coordinate choose a vertex carrying a nonzero
injection in that coordinate. The signed sum of incident currents
divided by that injection equals one. Multiply by this identity at
each unfilled position and expand. This includes the bare value in
every prescribed word span and extends each witness to all longer
lists. Transcendence of $\pi$ makes the two channels independent.

## Physical replay

Only the empty word enters the sixth-order bare detector.
The replay compares all 288 source assignments, 1,512 signed graph
symmetries and 192 exchanges of parallel placements. It sums both the
original assignments and the 24 reduced representatives with the
[original Wick and colour factors](original.md). For the checkpoint
it adds [the tetrahedral contribution](assembly.json) divided by 64
to the [previous checkpoint](../quadratic/assembly.json). A second
sum starts from the tree and theta inputs, rebuilds both decorated
sectors from all fifty four-loop graph files and adds each of the
three ladders and the twelve tetrahedral graphs once. Both sums agree.
The checkpoint still leaves 41,410 representatives on 4,160 graphs
after the parallel exchanges.

From this directory run the following read-only comparisons.

~~~sh
python -B currents.py
python -B verify_assembly.py
~~~

The first checks 2,688 polynomial conservation identities, 912 original
current coordinates against grounded solves and 48 mixed words with
repeated edges. For a new word call the function moment in
[verify_assembly.py](verify_assembly.py) with the graph index, four
balanced rational pairs and a list of zero-based edge and coordinate
pairs. It returns the rational coefficients of $\pi^3,\pi^5$.
