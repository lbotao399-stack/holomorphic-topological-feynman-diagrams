# Two distinguished covectors at degree four

Consider the [strict bracket](../#vector-bracket-and-the-first-drop-in-degree) at determinant four, with $7\le h\le9$ vector slots. The two potentials of the symmetric symbol $(4,2)$ may both be set to $u$. Write $k$ for relative momentum. Use the [pairing filtration](../pairings.md) first with $g_i=k(v_i)$. For $r=0,1,2$ pass to the quotient with $r$ marked slots. In each choice of these slots all other vectors have $k(v_i)=0$. On those other vectors apply a second filtration by the number of nonzero $u(v_i)$. Write $s=0,1,2$ for its first three quotients and $s=3$ for the entire remaining space.

For $s\le2$ use columns with $r$ pairings with $k$, $s$ with $u$ and the remaining $2-s$ copies of $u$ in separate determinants containing $k$. The bracket preserves both filtrations. At the diagonal counts $r,s$ only the following brackets contribute.

* A pair of unmarked vectors gives their bracket.
* An unmarked vector $v_i$ acting on a marked vector in slot $j$ multiplies its pairing by $q_j(v_i)$ and replaces the marked momentum by $q_i+q_j$ before extraction of the prescribed orders.

Indeed a pair of marked vectors leaves fewer marks of at least one type. The two lists of marked excesses are separately preserved by the first operation. In the second operation the sum of one list decreases by the unmarked excess in passing from source to target. Use the signs of the [distinguished-vector calculation](../seven/) with all slots ordered as unmarked, $u$-marked, then $k$-marked. Sort in each of the three groups independently.

## Why the second restriction works

Let $V$ have dimension five and $Q$ be the universal quotient on $\mathbb P(V^*)$. Write $\mathcal O_k(1)$ for the dual of the tautological line. For a choice of $r$ primary marks, the first restriction gives a coefficient of $k$-degree $4-r$ and potential factor $S^2 Q^*$. The primary marks have only the scalar momentum factors $T_i$ of the [slot resolution](../pairings.md#the-resolution). Each other slot has
$$
                  R_i^k=R_i/(T_i\otimes\mathcal O_k(-1)).
$$
On the projective bundle of lines in $Q$ let $\mathcal O_u(-1)$ be the tautological line. Sections of $\mathcal O_u(2)$ along the fibres recover $S^2 Q^*$. Multiplication by $u(v_i)$ embeds $T_i\otimes\mathcal O_u(-1)$ in $R_i^k$. Use the same resolution with $s$ prescribed secondary marks.

At resolution index $j$ there are $s+j$ secondary scalar slots. Resolve the other $R_i^k$ by their two-term presentations, using index $t$. After removing constant representation factors the terms are
$$
 \mathcal O_k(4-r-t)\otimes\mathcal O_u(2-s-j),
 \qquad t\le h-r-s-j .
$$
For $s+j\le2$ the fibre pushforward has degree zero and factor $S^{2-s-j} Q^*$. Positive base cohomology in degree $q$ requires
$$
             q-t\le (2-s-j)-(4-r)-1\le-1 .
$$
For $3\le s+j\le5$ the fibre cohomology vanishes. For $s+j\ge6$ the only fibre cohomology is in degree three and has factor
$$
            S^{s+j-6}Q\otimes\det Q,\qquad
            \det Q=\det(V^*)\otimes\mathcal O_k(1).
$$
Now $5-r-t\ge2$, so the base has no higher cohomology. This follows by presenting $S^\ell Q$ as the quotient of $S^\ell V^*$ by $\mathcal O_k(-1)\otimes S^{\ell-1}V^*$ when $\ell>0$. The total cohomological degree in this case is
$$
                     3-j-t\le s-3-t .
$$

Thus for $s\le2$ only the explicit products at $j=t=0$ can generate sections. Both the current and next filtered bundles have vanishing higher cohomology, so restriction to the quotient computes its character by the Euler formula. At $s=3$ total degree zero requires $j=3,t=0$ in the last case. The [last generators](../pairings.md#the-bound-and-the-last-generators) on the four-dimensional space $\ker k$ are two direct $u(v_i)$ factors and one determinant of four other vectors in $\ker k$. The determinant uses the line $\det Q$ above. In five-dimensional coordinates, for a volume form $\Omega$ and these four vectors $v_1,\ldots,v_4$, define the coefficient $c$ by
$$
             \Omega(v_1,v_2,v_3,v_4,\,\cdot\,)=c\,k .
$$
Multiply $c$ by a coefficient of $k$-degree $5-r$. One factor of $k$ eliminates $c$ by this identity. These formulas yield columns transverse in the primary quotient. To lift a pairing $u(v_i)$ use a separate remaining determinant $D(k)$ containing $k$ and no $u$, replacing the product by $D(k)u(v_i)-D(u)k(v_i)$ as in [degree six](../six/#lifting-the-actual-columns). At least $4-r\ge2$ determinants containing $k$ are available before assigning the two potential entries.

## Dimensions

At fixed excess $a$ and powers $b,c$ in the two distinguished directions let $j=a+1-b-c$. In the three remaining directions write $H_j$ for the symmetric power of degree $j$, zero for $j<0$. The unmarked slot character is $H_j H_1^*-H_{j-1}$ and either marked slot has character $H_j$. Take exterior powers separately at each excess and each of the three types. In variables $z_k,z_u$ for the two powers, multiply the character by
$$
 \left(1-\frac{z_k}{z_u}\right)
 \prod_{z\in\{z_k,z_u\}}
 \left(\sum_{j=0}^3(-z)^j\Lambda^j H_1^*\right)
$$
and extract the coefficient of $z_k^r z_u^{2+s}$ and determinant power four in the three remaining directions. These factors are the alternating exterior powers for the two shears and the change of representative of $u$ by a multiple of $k$. Equivalently they are the Weyl factors of the flag omitted from the three-variable denominator. For the primary count alone use four remaining directions, the symmetric potential factor $H_2$, a single shear factor through exterior degree four and the coefficient of $z_k^r$. The grid of order nineteen suffices. The least exponent in a remaining direction after the Weyl denominator and the shear factors is at least $-9-4=-13>4-19$. The fixed degree excludes any other congruent weight.

The [table](secondary) has columns $r,s,h$, then three increasing strings of excesses for unmarked, $u$-marked and $k$-marked slots, then the dimension. A dash denotes the empty string. At $s=3$ the first string combines all slots except the $k$-marked ones. Subtraction from the primary count at fixed first and last strings gives this last dimension.

| $r$ | $s$ | $h=7$ | $h=8$ | $h=9$ |
|---:|---:|---:|---:|---:|
| 0 | 0 | 15420 | 28991 | 30177 |
| 0 | 1 | 41742 | 105509 | 145239 |
| 0 | 2 | 26804 | 95898 | 179862 |
| 0 | 3 | 1010 | 8622 | 30733 |
| 1 | 0 | 60829 | 173475 | 259982 |
| 1 | 1 | 141575 | 550962 | 1088672 |
| 1 | 2 | 68328 | 390522 | 1074897 |
| 1 | 3 | 652 | 15001 | 98208 |
| 2 | 0 | 41572 | 168174 | 341469 |
| 2 | 1 | 97903 | 559124 | 1522597 |
| 2 | 2 | 35528 | 315574 | 1247508 |
| 2 | 3 | 0 | 3492 | 51852 |

Run `python3 -IB secondary.py | diff - secondary` to [recompute these counts](secondary.py). At $h=8$ the three primary dimensions are $239020,1129960,1046364$, leaving $187436$ in the primary subspace $r\ge3$ out of $2602780$. For the primary remainder the [symmetric generators](../pairings.md) use two direct $k(v_i)$ factors, a crossed pairing of $k,u$ on two more vectors and a contraction of $k\wedge u$ with a bivector. The dimension calculation uses no rank assumptions about the bracket.

The [explicit lift and transport formula](lift.md) determines the lower relative degrees when a bracket primitive is subtracted. At degree two the bracket summand splits off from the marked-vector complex.

## Rank bounds before coupling the quotients

Add the [bracket ranks at fixed $r,s$](bracket/) down the secondary filtration, then include the [remaining primary subcomplex](tail/). Each rank is a lower bound. The incoming and outgoing maps compose to zero.

| Primary count | Middle dimension | Incoming | Outgoing | Upper bound on cohomology |
|---|---:|---:|---:|---:|
| $0$ | 239020 | 70380 | 168628 | 12 |
| $1$ | 1129960 | 242298 | 887661 | 1 |
| $2$ | 1046364 | 162942 | 883422 | 0 |
| at least $3$ | 187436 | 17743 | 169693 | 0 |

Thus the primary subcomplex with at least two pairings has zero cohomology at eight vector slots. In the quotient with one primary pairing, a possible class can occur only at $s=1$. Before including the maps between quotients the full bound is
$$
              2602780-493363-2109404=13 .
$$

## The coupled bracket

Use the [joint test at primary zero](bracket/#coupling-the-three-lowest-secondary-counts). It replaces $168628$ by $161001+7639=168640$. The full upper bound becomes
$$
                      2602780-493363-2109416=1 .
$$
Here $493363$ is the sum of the four incoming bounds. No joint increase of the incoming ranks has been assumed.

For a closed degree-four symbol first solve the primary-zero equation and subtract the bracket of a lift of its primitive. In the primary-one quotient solve the secondary-zero equation by the same operation. Project the remainder to secondary count one. Its class belongs to a space of dimension at most
$$
                     550962-126411-424550=1 .
$$
Fix a section from the image of such classes to closed symbols with these first two projections zero, using rational elimination. After subtracting the section, remove secondary counts one, two and three in order. Remove primary count two by the four secondary steps, then solve on the [last primary subcomplex](tail/). In each case the remainder lies in the next filtered complex and is closed, since the bracket squares to zero. Choices of the first two primitives can further identify classes in the one-dimensional bound.

For the [physical reduction](../#ranks) this applies once relative degree five has been removed. Add the lifts (1) in the [transport calculation](lift.md) of the primitives to $Z_2$ and use the full change of generator, retaining every induced term. The calculation does not assume that a nonzero degree-four class exists or that the degree-five equation has been solved.
