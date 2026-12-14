# Independent verification of the simultaneous planar boundaries

I checked the [two seeds and the transferred identity](../../explore/sugra-11d-qme/curvature-coupling/third-order/constant-forms/planar-nine/simultaneous.md). The statements hold on the four indicated families. The replay uses only Python's standard library and takes the generator order, fields, and two seeds as specifications.

## Derivative orders and signs

The two seeds have respectively $4,4,3$ and $4,3,4$ powers on $A,B,C$, two powers on each of 5 and 6, and one on each of the four vector slots. This gives $19$ powers on waves and principal weight $38-8-15=15$. In the component with $m$ form inputs the ten actions have $(m+5)/2$ conversions costing one momentum and one $g$, the others costing neither. All ten increase weight by one. They preserve the derivative lower bounds of one on vectors and two on potentials. The potential factors remain field strengths. Hence the resulting symbols have zero constant insertion.

In the ordered product the first generator acts first on tests. At a slot of prescribed parity it acts on the polarization by the complement of two coordinates and a three-dimensional cross product, or by a signed interchange of two coordinates. The script checks all $1,000$ two-generator anticommutators on spanning lists at a five-component momentum, including equivalence modulo momentum on the potential block. Algebraically the anticommutator on vectors follows by contracting $f\wedge h\wedge p$ with a transverse vector. On potentials the same computation holds modulo $p$. Summing over a balanced list therefore annihilates the anticommutator. Saturation by all ten generators is invariant since $\det(\Lambda^2 h)=\det(h)^4$ on covectors. The insertion relation for $Q_g$ proves the same Ward equations for each differential.

## A smaller determinant calculation

On nine form tests each planar correction would violate the bound of $21$ transverse covectors from seven volume tensors. This count works before summing terms because every basis two-form occurs once, so each individual ordered term has the required diagonal torus degree. The three positions with at least three momenta are the planar ones. The four initial vector positions must receive exactly one conversion each. Positions $5,6$ receive none.

For $i=1,2,3$ a conversion contributes $[p_i f q_i c_i]$ with planar $p_i=a,b,c$, so $f$ must have one planar and one transverse index. Position four contributes $[q_6 f q_4 c_4]$ with all three specified entries transverse, forcing $f=e^0\wedge e^1$. Choose the other three generators among six mixed ones. Their assignments to $1,2,3$ enter with ordinary alternating sign, since interchanging two singly occupied positions changes their mutual sign and changes all exterior signs with other positions an even number of times. Thus just one three-by-three determinant is needed per choice. For the six remaining actions the replay tries all $3^6$ sequences on $A,B,C$, discards odd final parities, and counts the occupied odd positions before each hit, including those from the four assigned positions.

Let $d$ denote an ordered transverse determinant. After the actions write $x,y,z$ for the three remaining transverse potentials in seed order. Removing $[ab]^4$ from the four five-dimensional determinants in each seed gives the following two products.
$$
\begin{aligned}
 &d(x,q_1,q_2)d(y,q_3,q_4)d(z,q_5,c_5)d(q_6,c_6,q_5),\\
 &d(x,y,q_1)d(q_2,q_5,c_5)d(q_3,q_6,c_6)d(z,q_4,q_5).
\end{aligned}
$$
The first row has four minus signs before multiplying, the second has two. The script sums all $3!6!$ orders separately and obtains $U,V$ by finite differences over the $64$ subsets, using $\operatorname{tr}M^3=3\det M$ for traceless three-by-three $M$.

| $[ab]^7 W$ | $U$ | $V$ | $B_1/g^7$ | $B_2/g^7$ |
|---:|---:|---:|---:|---:|
| 1 | $-288$ | 0 | $-864$ | $-432$ |
| 1 | 0 | 72 | $-144$ | $-288$ |
| 1015625 | $-198799488$ | $-5140368$ | $-595275817500000$ | $-281975850000000$ |

The first two rows already suffice. At this degree symmetry on the three planar form slots supplies their alternating transverse volume after extracting the odd power $[ab]^7$. The six transverse matrices are symmetric arguments. The invariant on their diagonal has only the two monomials of degree six in the generators of degrees two and three, by diagonalizing on the dense distinct-eigenvalue locus. The last row tests both coefficients with every planar order recomputed.

## Fusions and normalization

For planar labels $k,l$ write $u=g(F_k\wedge F_l)^\sharp$, $t$ its transverse part, and $j$ the remaining cyclic label. Choose an independent transverse potential $\alpha_0$ and a transverse covector $e$ with $d(\alpha_0,\alpha_j,e)\ne0$. Use $f=\alpha_j\wedge e$ directly. In the Ward test starting with $u,\alpha_0,\alpha_j$ the second hit follows an odd input. Thus
$$
 g\,d(\alpha_0,\alpha_j,e) B(u,u_0,\alpha_j,\ldots)
 = B(-\iota_u f,\alpha_0,\alpha_j,\ldots).
$$
On the right the determinant is $-\alpha_j(t)d(\alpha_0,\alpha_j,e)$. Since $\alpha_j(t)=-g[kl]W$, the contribution after dividing is $[kl]W$ times the remaining coefficient. The equation applies to the full transverse-to-momentum vector $u$ even when its separate components fail that constraint. A mixed fusion gives a multiple of the planar rotation. Taking $f$ to be the wedge of the two remaining planar potentials kills all but that position in the corresponding single-hit equation. Two transverse legs wedge to zero.

At $g=-5$ the replay uses nonzero shifts on all four planar momenta. It checks the three full fusions, all eighteen mixed cases, and all 41 nonempty minors with unnormalized duals. It gives
$$
 W=13,\qquad R=2880,\qquad WL=-78624,\qquad WH=340704.
$$
For general inputs $L+H$ is alternating and of degree eight in the three planar determinants. Division by the Vandermonde leaves a translation-invariant symmetric quadratic in four entries, unique up to scale. The displayed data fix that scale to seven. Since $4B_1-2B_2$ and $B_1-2B_2$ extract $9U$ and $6V$ on removing $g^7[ab]^7W$, the respective denominators $63g^7$ and $42g^7$ follow. The preceding odd counts $k$ and $k+t-1$ for the two types of terms in the transfer give $(-1)^{k(k+1)/2}$ at level $k$. This checks all four restrictions without deducing an unrestricted comparison.

~~~sh
python3 -B notes/reviews/2026-12-13-double-boundary.py | cmp - notes/reviews/2026-12-13-double-boundary.json
~~~
