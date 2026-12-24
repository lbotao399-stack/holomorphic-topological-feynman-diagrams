# The incoming transverse differential leaves at most six dimensions

The [final marked calculation](plane-witt-six/) removes the remaining weight-sixty plane cohomology in degree eleven.

In the [two remaining plane layers](plane-witt-pair.md) the first transverse differential has the following bounds at weight sixty:
$$
 \begin{array}{c|rrr}
  \text{transverse count in degree eleven}&
   \dim\ker\ \text{at most}&\operatorname{rank}\ \text{incoming}
       &\text{remaining at most}\\\hline
 3&9&3&6\\
 4&21&21&0 .
 \end{array}
$$
In particular only $m=3$ can contribute at [order eighteen](generic-eighteen.md), and it is detected by a single position, six horizontal tails and no positive Witt inputs after translation.

## The sources in degree ten

Write $C_m$ for the associated layer with $m$ transverse inputs, including the degree shift by $m$. Use the [horizontal tail filtration](plane-witt-mark.md#marking-one-transverse-argument) at fixed $m$, then the active Koszul calculation and the [partition pieces](plane-witt-blocks.md). For $m=2$ the only piece at positive $u$ degree is the pair with $u_1=-u_2$ at equal positions and multiplicity one when that degree is even. Indeed the remaining relation is $u_1(x_1-x_2)=0$, and invariance requires even degree.

In the table $s$ counts tails, $b$ counts independent positions, $d$ is the centered internal degree, and $q_0,D$ denote the positive Witt degree and polynomial parameter. Write $N_i$ for the chain dimensions after contracting the positive Witt bracket at degree $i$. The [rank calculation](plane-witt-incoming.log) gives all the nonzero degree-ten sources.
$$
\begin{array}{ccccc|r|r|r|r}
 m& b&s&d&q_0&D &(N_0,N_1,N_2,N_3,N_4)&
 \dim H^{q_0}&\text{multiplicity}\\\hline
 2&1&4&0&2&25&(94,156,81,16,0)&3&1\\
 3&1&1&0&4&30&(1,2,2,2,2)&1&5\\
 3&1&1&1&4&31&(1,2,2,2,2)&1&5\\
 3&1&2&0&3&27&(14,26,21,14,4)&1&5\\
 3&1&2&1&3&28&(14,27,23,15,4)&1&5\\
 3&2&0&0&4&32&(1,2,2,2,2)&1&1
\end{array}
$$
Here $q_0=9-m-b-s$ and $D=31-b+2m-\binom m2-ms+d$. For the one-position pieces $d=(m-1)(m-2)/2-\ell$ in terms of the [distribution order](plane-witt-mark.md#the-first-active-degree). The two-position piece is a pair and a singleton.

The dimensions in this table are exact over the rationals. In each indicated complex all other positive Witt degrees have zero cohomology modulo $251$ by direct ranks. There are no higher bracket representatives since $D<35$. Consequently the same vanishing holds over the rationals. The alternating sum of the displayed dimensions equals the Euler characteristic of the original complex over either field, as contraction over the test field preserves that alternating sum. This determines the rational middle dimension.

Each class lifts to $H^{10}(C_m)$. Indeed the replay checks vanishing in degree nine on every piece, so none is killed by an incoming differential. At $m=2$ all degree-eleven pieces vanish. At $m=3$ they vanish for $s<2$ and for $(s,b)=(2,1)$. The only source with two tails has active degree one. It cannot have a higher differential into active degree two at the same tail count, since after taking active cohomology the higher differentials lower active degree. Equivalently, the truncation through active degree one is a subcomplex at fixed tail count. Subsequent corrections lower the tail count. These checks give
$$
                    \dim H^{10}(C_2)=3,\qquad
                    \dim H^{10}(C_3)=21 .
$$

## Detecting all the incoming classes

Use the [marked quadratic argument](plane-witt-mark.md#the-leading-marked-map) on the one-position terms and the [singleton exchange](plane-witt-pair.md#the-leading-map-on-active-cohomology) on the last term. The one-position proof applies also to $m=2$. After setting the marked $u$ to zero the sum of the other $u$ variables is a nonzero divisor, and the inserted Witt field is still positive since its index is at least $m-1=1$.

The marked chain computations use $(q_0-1,D-m+1)$ and $s+1$ tails. In table order the unmarked outgoing rank, incoming rank and additional image rank from the marked cycles are
$$
 (62,16,3),\ (1,0,1),\ (1,0,1),\
 (9,4,1),\ (10,4,1),\ (1,0,1).
$$
Their respective sums are $81,2,2,14,15,2$, the entire middle spaces. The [replay](plane-witt-incoming.py) verifies the full cycle boundaries on both sides of each map. It also checks vanishing on every preceding marked piece in total degree ten with marked tail count at least five for $m=2$ and at least one for $m=3$. This proves injectivity over the rationals by the [cone comparison](plane-witt-pair.md#detection-and-ranks) and detects the images through all the indicated filtrations. Thus the first transverse differential itself is injective on both degree-ten sources.

It remains to identify the possible six dimensions. Without restricting to a mark, the first transverse differential preserves the upper bound on the tail count. For a bracket with a horizontal input, a tail vanishes at the selected transverse position. Every other tail is divisible by the product over the remaining positions. For a bracket of transverse inputs, fuse the two positions. A tail acquires a repeated factor there, so it remains a tail even when the derivative in the bracket hits its polynomial. Consequently the three-dimensional incoming image from $C_2$ lies in the part of $C_3$ with at most four tails. By the [outgoing calculations](plane-witt-pair.md), the kernel in that part has dimension at most three. It is therefore exhausted. Only the $m=3$, $s=6$, $b=1$, $d=0$ piece remains, with $q_0=0$, $D=15$ in degree eleven and tail exponents $0,1,2,3,4,5$.

All other transverse counts were already excluded by the [Witt layer calculation](plane-witt.md). The result is an upper bound for the Cartan-relative plane group and hence for the quadratics-relative group. It does not prove survival of a class.

Run `python3 -IB plane-witt-incoming.py | cmp - plane-witt-incoming.log` with the preceding replays.
