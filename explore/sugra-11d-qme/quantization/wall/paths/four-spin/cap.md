# The first two spatial rows after removing cycles

Let $E$ be the five-dimensional space of first derivatives. Use the actual orthogonal coefficient module of four ordered spinors at fixed momentum order, with all gauge arguments positive. Resolve the quotient setting all closed cycles to zero by the [shifted exterior copy of the cycles](../nine.md#including-all-products-of-traces). At gauge degree $Q$ count each exterior copy with its shift. Before adjoining the three spinor momenta, write $\mu$ for a spatial type in this cohomology and $i=|\mu|-Q$. For $\mu_1\le9$ the following bounds hold.

* At even $0\le Q\le12$, $\mu_1+\mu_2\le Q$.
* At even $0\le Q\le14$, $\mu_2\ge Q/2$ implies $i=0,1$.

The shifts here are for the resolution of the actual module. In the resolution of its kernel they would be smaller by one.

## The higher terms

At fixed order extend the four positive spinors by simultaneous reflection, as in the [finite-rank calculation](finite.md). Use both orthogonal branches of column lengths $u,v$, and $p=(u+v)/2,\ b=(u-v)/2$. In the free resolution of this covariant the cycle algebra acts freely. The exterior-copy construction therefore computes the open-path quotient of the resolution. Positive splitting gives exterior words. On this page every spatial index uses exactly one gauge letter, so the resolution degree is $i$.

The degree-zero term has $p$ paths. The first relation has $17-p$ paths at $i=1$. At $i\ge2$ the only possible generators in our range have transposed shape
$$
       (18+t,17-u,v+1,1^t),\qquad i=2+t,\quad t\ge0 .
$$
Indeed their minimum degree is $16-b$, and two or more sign changes after the first entry give minimum at least sixteen by the [shifted sequence](finite.md#the-first-relation). It suffices to bound the quotient by $i=0,1$, with the outgoing map at $t=0$ set to zero. Use three even heads $1,2,3$ and one odd tail $\tau$. The first head needs $18+t$ entries. The singletons $X_{11},X_{12},X_{13}$ are exterior columns of capacity five. The mixed singleton $B_j$ with ends $j,\tau$ is a commuting column. Each word of length $k\ge2$ supplies at most $k-1$ first heads. Thus
$$
  18\le10+\min(5,17-u)+\min(5,v+1)+Q-16+b .
$$
The excess of the word lengths over one per word is $Q-16+b$.

For $t>0$ the outgoing linear map deletes a first head and a tail. It is nonzero before path specialization by exactness and minimality. No other target fits, since $b\ge2$ and a family of minimum degree at least sixteen would have at least $16+i-1$ paths, more than the source generator. The two removed boxes are a vertical strip after transposition, of Pieri multiplicity one.

## A mixed calculation of the highest coefficients

Take coinvariants for the replacements $1\to2,3,\tau$, then the common kernel for $\tau\to2,3$, then the required ordinary highest type on $2,3$. The first quotient agrees with the first-head highest space by orthogonal decomposition into the images of these lowerings and the common kernel of their adjoints. Both spaces are stable under the remaining matrix units on $2,3,\tau$ by the matrix-unit relations. This gives the indicated highest coefficients in the original order $1,2,3,\tau$.

The cap deleting $1,\tau$ with opposite signs in the two orders anticommutes in the graded sense with the odd replacements and commutes with the even ones. In particular $1\to\tau$ preserves the cap by cancellation of the two equal first-head labels. The cap descends through this calculation and squares to zero by the two orders of deletion. It tests the preceding linear cover by the [endpoint tensor argument](../determinant.md#which-joining-map-is-tested). Thus exactness of the tested differential suffices. All operations at fixed $t$ commute with the permutation projections.

Resolve the first coinvariants by chains and the two odd kernels by cochains. In the latter differential include the induced action on the first chains by the bracket. There is no higher homology at the required highest weights.

1. For the first chains the first weight is $18+t$ and the remaining total is $18-2b+t$. In a Schur summand with ordinary rows $\lambda$ the positive homology of the abelian column replacing the first head in degree $a>0$ has first weight $\lambda_{a+1}-a$ and remaining rows beginning with $\lambda_1+1$, by the [parabolic homology formula](https://doi.org/10.2307/1970237). Thus the remaining size would exceed the first weight. This applies with the odd tail as well. Compute first on sufficiently many ordinary remaining labels, at fixed remaining polynomial degree. The chain functor is a sum of permutation summands in those labels, with maps given by permutations. Evaluating the same functor on the graded space of two even and one odd remaining labels is exact in characteristic zero.
2. For each remaining Schur summand with second row positive the module on two even and one odd label is free over the exterior algebra of $\tau\to2,3$. Indeed its diagram contains the two-by-one rectangle. The hook character has the two factors $(x_2+y)(x_3+y)$, with $x_2,x_3,y$ the corresponding characters. The two opposite replacements generate from the top even filling by the [matrix-unit argument](../determinant.md#the-two-colour-spaces). The dimension is four times the dimension of that filling space, so this is a free exterior string, also for the reverse replacements by adjunction. For a single row of length $m$, the odd differential takes a coefficient linear in $\tau$ to multiplication by the pairing of the even column with the two cochain variables. It is injective on that component. At cochain degree $j>0$ the remaining cokernel is the traceless product of the $m$th symmetric power of the even plane and the $j$th symmetric power of its dual, of highest weight $(m,-j)$. This follows by removing the single pairing factor, or by the two-row string rule. The required second weight $v+1$ is positive.

Denote by $p_2,p_3\in\{0,1\}$ the chain counts for the two even replacements, $k$ the chain count for $1\to\tau$, and $j_2,j_3$ the two cochain counts. Put $j=j_2+j_3$. At total degree $Q$ the word weights in order $1,2,3,\tau$ and the excess $e$ are
$$
 \begin{aligned}
 &(18+t+p_2+p_3+k,\ 17-u+j_2-p_2,\ v+1+j_3-p_3,\ t-j-k),\\
 &e=Q-16+b+p_2+p_3+k-j .
 \end{aligned}
$$
Indeed the letter count is $Q+2+t+p_2+p_3+k-j$. Write $E_2,E_3$ for the two middle weights. Counting first heads again gives
$$
 18\le10+\min(5,E_2)+\min(5,E_3)+Q-16+b-k-2j ,
 \qquad p_2+p_3+k+j\le Q-6-b .
$$
The second bound follows by using $E_2+E_3$ in the first. Also $t\ge j+k$. These resolutions are bounded at each fixed spatial weight. Taking the cap first at fixed chain and cochain counts gives an upper bound before the final ordinary highest projection.

## One skew column

Isolate the joining $X_{12},B_1\to D_{12}$, where $D_{12}$ is the open doubleton. To do so give a monomial the sum of its $X_{12}$ and $B_1$ counts plus twice its cap cochain degree. This never decreases. The two $B_1$ factors alone give zero since their spatial columns commute and the doubleton alternates. The displayed joining has one orientation with the requested pair of labels, hence a nonzero coefficient. In the no-cycle quotient the preserving operator is therefore a common nonzero scalar times
$$
        (D_{12})_{ij}\,
          \frac{\partial}{\partial (X_{12})_i}
          \frac{\partial}{\partial (B_1)_j}.
$$
The spatial derivatives in the denominators have dual variance. Here and in the program the end labels identify the columns. At $t=0$ no $B_1$ occurs and the outgoing arrow is already zero.

Let $d,y,a$ be the counts of $D_{12},X_{12},B_1$. The [six-dimensional skew calculation](../spin-nine/#a-six-dimensional-skew-matrix) divides by the exterior top of $X_{12}$ and uses the three pairs of rows
$$
 \lambda=(z_1,z_1,z_2,z_2,z_3,z_3),\qquad
 z_1\ge z_2\ge z_3\ge0,\qquad z_1+z_2+z_3=d+a .
$$
Keep $\lambda_{y+1}=a$. Omit that row and add one to each preceding row to get the five spatial rows $\alpha$. The other exterior columns have lengths given by $X_{11},X_{13},X_{22},X_{23},X_{33}$ and every other nonsingleton word. A column of length $g>0$ adds at most $\min(2,g)$ to the first two rows and at most one to the second. Bound the two remaining commuting columns by their entire degree in either test.

The [enumeration](cap.py) retains up to 45 letters, automatic for $\mu_1\le9$, and every label distribution without the last ordinary highest projection. At $Q\le10$ the list is empty. At $Q=12$ the 56 profiles have first-two-row sum at most eight. At $Q=14$ the 3555 profiles with the elementary width tests have second row at most five whenever their first-two-row bound reaches fourteen. This proves the higher-term assertion.

## The first relation at small degree

Only $i=1$ can still violate $\mu_1+\mu_2\le Q$ through twelve. Then $Q+1$ letters are all in two directions. Only singletons and doubletons occur, with at most six singletons. Thus
$$
                Q+1\ge 2(17-p)-6\ge12 .
$$
At even $Q\le12$ only $Q=12,p=8$ is possible, with five singletons and four doubletons. The [first cap](finite.md#the-cap-on-the-first-relation) has exponent one. With cycles set to zero its only operation joins two singletons. The map on the fifth exterior power of the six singletons is contraction by the nondegenerate alternating form given by the spatial area and the symmetric species metric, followed by multiplication by the one doubleton variable. It is injective by the symplectic exterior strings. This holds on each head summand since the contraction is equivariant. It removes the last possible violation.

Run `python3 -IB cap.py | cmp - cap.log` for the [bounds](cap.log).
