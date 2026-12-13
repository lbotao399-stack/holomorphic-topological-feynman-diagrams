# Independent verification of the other six diamonds

The [calculation](2026-12-13-other-diamonds.py) checks graphs 419–421 and their split versions 423–425. It keeps both source coordinates formal, integrates each split square separately, evaluates the scalar factors through the position-space tetrahedron, and checks all 144 original placements. The [receipt](2026-12-13-other-diamonds.json) uses the rows $c^4,c^3,c^3d,c^2d(d+1)$ and columns $\pi^3,\pi^5,\pi^7$ of the [source frame](../../explore/five-d-cs-costello/order-six/diamonds/right.md). The last row is zero on all six graphs. On 420, 421, 424 and 425 only the $c^3$ row survives. The three split polynomials equal $-2/3$ times the respective unsplit ones, including 423 where the polynomial has more than one term.

| Unsplit graph | Monomials before integration, with sources formal | Distinct scalar powers |
|---|---:|---:|
| 419 | 144,680 | 21,004 |
| 420 | 222,788 | 36,294 |
| 421 | 213,929 | 31,364 |

## Exterior factors

Use the [left contraction](../../explore/five-d-cs-costello/order-six/diamonds/left.md) in its fixed current frame. The off-diagonal entries of the inverse left block are $-(r/s)\mu_i\mu_j$ by the rank-one inverse formula. Of the 15 Pfaffian pairings, three pair the two right indices together and twelve attach them to separate left indices. With all four left differentials required, the latter contain one factor $-r/s$, two factors $1/s$ and the four $\mu_i$. Thus their relative coefficient is $-12r/s^3$. Substituting $s=-\beta R/F$ and $r=X/\beta$ gives the longitudinal correction $X+4F$ of the displayed formula there. On the right, moving each downstream fraction to the end of the ordered list of path lengths gives the signs $+,-,-$ on 419–421, canceling the corresponding orientation signs in the left contraction.

For an independent calculation on the five paths $45,46,47,56,57$, use the two triangular cycles and a through path given by
$$
 (1,-1,0,1,0),\qquad(-1,0,1,0,-1),\qquad (0,1,-1,0,0).
$$
The internal change of basis has determinant one. The through path is $7\to4\to6$. Route each inserted source from the downstream endpoint of its marked path to 6, adding its downstream fraction on the marked path. Solve the two internal equations by the adjugate metric. The replay checks the tree-complement polynomial as the determinant of this metric.

In the notation $C,b,H_R$ of the left calculation, take the last path as scale for the radial coefficient. Use all six remaining columns, including the two tail columns. The coefficient of $H_R\wedge b_1\wedge b_2$ is one six-row determinant. The other coefficient is the sum of three such determinants since
$$
 \det(C)(\Omega_C)_{12}=
 C_{22}dC_{11}\wedge dC_{12}
 -C_{12}dC_{11}\wedge dC_{22}
 +C_{11}dC_{12}\wedge dC_{22}.
$$
The tail-length Jacobians are restored at integration. The program checks every exact polynomial division, including the division by the right determinant after the global voltage substitution. Its symbolic result has only the five source powers $c^4,c^3,c^3d,c^2d,c^2d^2$. This establishes the support directly. Thirty original rational charts, using the [complementary incidence determinants](2026-12-13-k4-six.md), check the signed expressions and metric determinants, including two opposite split orderings on each split graph.

## Separate integration of the split square

Use the parallel variables of the [418 and 422 review](2026-12-13-diamonds.md). In the normalized frame let $x$ be the ratio of the parallel resistance to the central total and $s_0$ the outgoing lead fraction. With downstream fractions $m,n$ the left offsets are $z=x(m-n)$ and $w=s_0+xn$. On the split square these formulas still hold, with a minus sign in the density from oriented exchange. On $m<n$ swapping the first two sources reverses the terminal determinant while interchanging the two tail fractions. This gives the same negative sign for the formula in the original ordered sources. Equivalently the signed gap factor in the left numerator changes from $t_1t_3$ to $t_2t_3-t_1t_4$ inside the ordered continuation, and the overall orientation changes sign.

For a power $z^a w^b r^i s^j$, where $r,s$ are the two right fractions, the latter give $1/((i+1)(j+1))$. For $0\le l\le b$ take the binomial coefficient $\binom bl$ and integrate the lead variables first. Their multiplier is
$$
 \int_0^1 x^{a+l-1/2}\frac{(1-x)^{b-l+1}}{b-l+1}\,dx
 =\frac1{b-l+1}\sum_{t=0}^{b-l+1}
 \frac{(-1)^t\binom{b-l+1}{t}}{a+l+t+1/2}.
$$
The remaining $(m-n)^a n^l$ has respectively triangle and square moments
$$
 \frac{a!\,l!}{(a+l+2)!},\qquad
 \sum_{t=0}^a\frac{(-1)^t\binom at}{(a-t+1)(l+t+1)} .
$$
For the unsplit case the share factor is $3\pi/8$. In the split case the product of the two path lengths replaces the square of the second length, changing the share factor to $\pi/8$. Together with the orientation and $3/8$ of the left formula the two multipliers are $9\pi/64,-3\pi/64$.

For each of the 88,662 scalar settings counted by graph, use $q=13/2$, link indices $a,b$ and side totals minus $2q$ denoted by $x,y$, respectively. In the gauge of unit left resistance the two link integrals and the right scale integral give
$$
 B(a,q-a) B(b,q-a-b) B(y,x).
$$
Divide by $B(q-x,x)B(y,q-y)$ to compensate for the two added edges. The [one-star position method](../../explore/circuit-general/cores/odd_three_point.py) evaluates 630 distinct completed side settings, checking convergence individually. All three unsplit source polynomials match the [production receipt](../../explore/five-d-cs-costello/order-six/diamonds/right.json), and each independently integrated split polynomial passes the stated identity.

## Strict signs for the sum of eight graphs

The checks multiply the four matrix units in each trace, use permutation determinants and recompute the automorphism divisors. The six new graphs and the [other two](2026-12-13-diamonds.json) sum to the [archived diamond coefficients](../../explore/five-d-cs-costello/order-six/diamonds/assembly.json). After division by $64(\epsilon\pi\nu)^3$ the coefficients multiplied by $10^{20}$ obey the following strict bounds.

| Power of $N$ | Lower | Upper |
|---:|---:|---:|
| 0 | −8,256,420,119,152 | −8,256,420,119,151 |
| 2 | −5,109,668,388,510 | −5,109,668,388,509 |
| 4 | −33,612,367,259 | −33,612,367,258 |

The coefficient of $N^6$ is zero. Each interval follows by bounding $\pi=16\arctan(1/5)-4\arctan(1/239)$ between the rational limits from 24 and 25 terms of each alternating series and bounding each power separately. Thus the eight contacts give a negative contribution for every real rank parameter. This does not determine the full sixth-order answer.

Run with the repository's Python dependencies from the root.

~~~sh
python -B notes/reviews/2026-12-13-other-diamonds.py | diff -u notes/reviews/2026-12-13-other-diamonds.json -
~~~
