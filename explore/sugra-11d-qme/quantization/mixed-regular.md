# The relative image on the map-rank-four open through sixth order

In principal weight $5T$ and degree $T+12$, for $T=3,5,7,9$, the map from relative to absolute cohomology supported at $f=0$ on the open of pencil rank at least four is zero. Indeed the [regular scalar test](mixed-gluing.md) vanishes in all four cases. The assertion concerns this image only. It does not remove lower-rank support or control a class given only in the absolute complex.

## The finite differential

Use the [Laurent moment](mixed-moment.md). For $r\ge2$ denote by $M_{r,m}$ the coefficient of $z^{-r-1}R^{m+1/2}$ in $M(P)$. Replace the commuting variables by $b_{j,r}=M_{r,j+r}$ for $j\ge0$. This is a triangular polynomial coordinate change, with inverse obtained in increasing $r$. In particular $b_{0,2}=-(4/5)h_{0,2}$, and only nonnegative powers occur. When $j<0$ one must still compute the dependent moments. The full formula for either sign of $j$ is
$$
 M_{r,j+r}=
 \frac{3r!}{2(3/2)_{j+r}}
 \sum_{\substack{1\le l\le\lfloor r/2\rfloor\\j+l-1\ge0}}
 (-1)^l(3/2)_{j+l-1}
   [q^{j+l-1}y^r]\frac{P^l}{l!}.
$$
It follows by differentiating each power in the moment expansion. At $j\ge0$ the $l=1$ coefficient is invertible and the other summands use strictly smaller $r$. The nonconstant moments vanish unless $r\ge2$ and $2m\ge r+2$.

For $z^pR^s$ the planar action on $M_{r,m}$ multiplies it by $-s(r+1)-p(m+1/2)$ and changes the indices to $(r+1-p,m+s-1)$. The coefficients of $R^l$ and $zR^l$ in the two compensators are obtained by applying this rule to the moments with indices $(p,l-s+1)$ and $(p-1,l-s+1)$ and dividing by $l$ and $l+3/2$ respectively. Here $l\ge1$. The differential of an even coordinate is minus the corrected action with each bare generator replaced by its exterior coordinate. The differential of an exterior coordinate uses minus the corrected bracket. Two compensators cannot bracket into a power of $z$ at least two. These are all terms of the [scalar lift](mixed-moment.md#a-scalar-lift).

At exterior count $n$ let the middle space have $\sum e=4T-4$ and $\sum S=5T$ in the [weight table](mixed-support.md). The differential raises $n$ by one, lowers $\sum e$ by one and preserves $\sum S$. Thus the source has count $n-1$ and excess one higher, and the target has count $n+1$ and excess one lower. To enumerate, omit $b_{0,2}$ initially. Its nonnegative exponent is determined by the remaining $S$ weight. The only negative excesses are $-3,-1$, each exterior, so no other single letter can exceed the requested excess by more than four. The middle counts satisfy $n=2\bmod 4$. The ten smallest exterior excesses sum to $26$, and the fourteen smallest sum to $58$. This gives all rows of the table below.

## Ranks

All ranks used as lower bounds are over $\mathbb F_{1009}$. The denominators in the finite coordinate changes and recursions are invertible, as checked at each inversion. The composition over the rationals is zero by the scalar lift. The last two columns are additional ranks beyond the differential preserving the total commuting degree. Each row is exhausted exactly.

| $T$ | $n$ | Source | Middle | Target | Linear in | Linear out | Extra in | Extra out |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 58 | 170 | 205 | 54 | 112 | 0 | 4 |
| 3 | 6 | 194 | 24 | 0 | 24 | 0 | 0 | 0 |
| 5 | 2 | 416 | 1,718 | 2,938 | 398 | 1,314 | 0 | 6 |
| 5 | 6 | 4,506 | 1,235 | 139 | 1,094 | 136 | 5 | 0 |
| 7 | 2 | 2,432 | 12,718 | 27,515 | 2,355 | 10,359 | 0 | 4 |
| 7 | 6 | 59,539 | 24,389 | 5,210 | 19,602 | 4,729 | 56 | 2 |
| 9 | 2 | 12,324 | 77,559 | 200,964 | 12,010 | 65,544 | 0 | 5 |
| 9 | 6 | 569,523 | 304,955 | 93,887 | 225,258 | 79,264 | 394 | 39 |
| 9 | 10 | 7,019 | 234 | 0 | 234 | 0 | 0 | 0 |

The total degree in the $b_{j,r}$ never decreases. For the largest row only, take the filtration by this degree below seven and group all degrees at least seven together. The associated graded differential therefore keeps just the degree-preserving terms below seven and all higher terms on the last block. Exactness of this associated graded complex in the middle suffices by the finite filtration. This is the only truncation in the table.

To reproduce the ranks, let $P,Q$ be the incoming and outgoing matrices and use columns of $P,Q^\mathsf T$, both indexed by rows of the middle space. Eliminate separately at each equal commuting degree, first on $Q^\mathsf T$. In eliminating $P$, omit the middle coordinates used as pivots of $Q^\mathsf T$. The projection does not reduce the linear incoming rank. An incoming vector supported just at these omitted positions would be in the kernel of the linear outgoing map, while those positions index independent outgoing columns. The program verifies zero composition in the actual filtered test modulo $1009$.

For either matrix of columns write $J$ for its chosen column set and $I$ for the corresponding pivot positions in the middle space. The full submatrix on $(I,J)$ is invertible by triangularity in the commuting degree. For each middle position unused by either linear elimination, start with its coordinate covector and add a unique combination of coordinates in $I$ annihilating all columns in $J$. Solve degree by degree with the recorded elimination, using opposite degree orders for the two matrices. The rank of the responses of these adjusted covectors on the remaining columns is a lower bound on the additional rank. Indeed they annihilate the already independent columns. This is sufficient without choosing a basis of the full kernel or assuming the absence of further filtered differentials. For instance the last nontrivial middle space satisfies
$$
 225258+79264+394+39=304955 .
$$

[Generator](mixed-regular.py), [modular elimination](mixed-regular.cpp), [replay](mixed-regular.sh), [output](mixed-regular.log). Run with Python 3.10 or newer and a C++20 compiler.

~~~sh
bash mixed-regular.sh | cmp - mixed-regular.log
~~~
