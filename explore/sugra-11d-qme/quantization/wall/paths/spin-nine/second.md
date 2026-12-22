# The second family at determinant order nine

At vector number $h$ take the point degree $q=21-h$ and spatial derivative weight $45+h$. We show that the [second family](../spin-kernel.md#resolving-the-covariants) contributes zero after positive gauge splitting and the resolution differential, for every second momentum degree $l$. This argument does not use the insertion of a gauge first jet. As in the [first family](README.md), take the cycle filtration and keep the closed currents as spectators. Each upper vector label can be moved to the target, so the polynomial factors before these polarizations require fifth row at least nine. There is one horizontal strip for the spinor momentum and one per vector.

Let $2m$ denote the Clifford degree, $e$ the excess of the open paths over one letter per path, and $q_c$ the total current degree. The [endpoint count](../spin-secondary.md#the-surviving-distribution) gives
$$
             e+q_c=4-m-h,\qquad e\ge2-m .
$$
Thus $0\le h\le2$, $0\le m\le4$, and the only possible current is one two-form at $h=0$.

## Clifford degree zero

The full scalar resolution has no required cohomology at this position. Without a current the [four-plane bound](../skew4/) in degree twenty-one gives second row at most eight. In degree twenty the [one-hole calculation](../twenty.md) gives second row at most seven. In degree nineteen the [point calculation](../nineteen.md) gives second row at most five. All three bounds apply with joining to cycles omitted. Adding the spinor and vector strips cannot give fifth row nine. A two-form current at $h=0$ uses the degree-nineteen bound and adds one vertical and one horizontal strip, which is still insufficient.

It remains to exclude the connecting target in the first family at $q+1$. There the shape is $(17+t,17,1^t)$ and $e+q_c=5-h$. In the order with the two heads first there are at most three exterior singleton columns, two horizontal mixed singleton strips and one exterior column per longer path. At least seventeen head-head paths are required, hence $e\ge2$. Before all horizontal strips the width is at most $3+e+q_c/2\le8$. There are at most four horizontal strips unless $(h,q_c)=(1,2)$ or $(2,0)$. In those cases $e=2,3$ respectively. With fourteen head-head singletons all three remaining paths must be head-head doubletons. The singletons use at least thirteen second labels, and the doubletons use three more. With fifteen head-head singletons at least one doubleton is required and again at least sixteen second labels are used. The second head weight is seventeen, so the second mixed strip has length at most one. Include it in the initial width to get at most $3+e+q_c/2+1\le7$, with four strips left. This excludes the connecting target and proves the assertion at $m=0$.

## The last even label

Suppose $m\ge1$. Write $U$ for the two ordinary heads, $W$ for the two odd tails and $Z$ for the remaining even line. Use the order $U,W,Z$. For the shape
$$
                    (18+a,18+b,2+2m,2^b,1^{a-b})
$$
the highest weights on the three blocks are $(18+a,18+b)$, $(a+1,b+1)$ and $2m$. Indeed the odd labels take the first two columns below the two head rows and the last even label takes the remaining part of row three.

In the transposed tensor space $M$ of open paths let $K$ consist of the two even replacements $U\to Z$ and $P$ of the two odd replacements $W\to Z$. Subscripts here denote coinvariants, that is, the quotient by the images of the indicated operations. Set
$$
                         N=(M_K)_P .
$$
The mixed contraction $\Delta$ of [the endpoint calculation](../endpoint.md) has $Z$ in its radical and descends to these quotients. The four ordinary mixed lowerings $U\to W$ act on $M_K$ and $N$. The entire matrix superalgebra on $U,W$ acts on $N$, since it preserves the span of $K,P$. At fixed $Z$ count this is a quotient of a direct sum of tensor powers on $U,W$, hence a direct sum of covariant Schur modules by the [tensor commutant argument](../determinant.md#the-two-colour-spaces).

Identify $W=U^*$ and select diagonal character $(\det U)^\ell$. Thus the net head and tail counts $u,w$ satisfy $u-w=2\ell$. In $N$ at $Z$ count $2m$ let $H_\ell$ denote the mixed highest space. At $\ell=17$ this picks precisely the required shapes once each. Indeed highest projection first in $Z$ and then in the mixed labels is equivalent to projection for the order $U,W,Z$, by taking orthogonal complements of all lowering images. The second odd weight is positive since the third row has length $2+2m$. This also follows directly from the branching calculation below. The tested joining on $H_{17}$ is a rank lower bound for the actual joining by the [nonzero covers](../spin-secondary.md#linear-maps-between-the-generators) and the forest comparison there. All statements of exactness below concern this test complex.

Let $L$ denote the three symmetric lowerings $U\to W$, and $C_\ell$ the indicated character in $N_L$. The [endpoint exact sequence](../endpoint.md#taking-a-quotient-before-the-joining-map) applies on $N$:
$$
                 0\longrightarrow H_\ell\longrightarrow C_\ell
                      \longrightarrow H_{\ell+1}\longrightarrow0 .
$$
At fixed $e$ the last arrow raises $q=\ell+m+e+q_c$ by one. Consequently it suffices to exclude $C_\ell$ at $q=21-h$ successively for $\ell\ge17$.

## Two elementary facts on the colour representations

First, in a covariant Schur module on $p$ even and two odd labels, $p=1,2$, assume the first $p$ rows contain a $p$ by two rectangle. The module is free over the exterior algebra of the $2p$ replacements from even to odd labels. Indeed the ordinary highest block for these two sets of labels generates under the replacements by the ordered product theorem and the tensor commutant argument. To see equality of dimensions, use the ordinary character with variables $x_i$ on even labels and $y_r$ on odd labels. It is divisible by every $x_i+y_r$. At $x_i=-y_r$ the corresponding two factors cancel in the generating series for complete supersymmetric functions
$$
                    \prod_r(1+y_r t)\prod_i(1-x_i t)^{-1}.
$$
The Schur determinant then vanishes by the smaller hook bound. In a hook tableau the number of odd entries ranges from the number of boxes below row $p$ to at most that number plus $2p$. Thus after extracting all $2p$ factors the remaining character is homogeneous in the odd entries. Its value is fixed by the term of lowest odd degree. This gives exactly the highest block character times $\prod_{i,r}(1+y_r/x_i)$, proving freeness. The opposite replacements have the same freeness by taking adjoints on tensor powers.

In particular taking $L$ coinvariants can be resolved by the chains $\operatorname{Sym}^r L$ in all diagonal positions we use on $N$ or $M$. Every covariant summand that enters has second head row at least $\ell\ge17$. Indeed all factors other than the $U$ entries are dual polynomial for this diagonal action, including the chain factors. Hence the ordinary $U$ type must be $(\det U)^\ell$ times a polynomial type. Restriction from all four odd lowerings to the three in $L$ preserves freeness.

Second, on $M_K$ the $P$ operators have a particularly simple description at large second head row. Fix the ordinary $U$ type $\mu$ and an endpoint Schur summand $\lambda$. At physical $Z$ count $z$, taking $K$ coinvariants retains exactly the $GL(U\oplus Z)$ type $(\mu_1,\mu_2,z)$ with its $Z$ entries in the bottom row. This is the usual highest projection for $GL_3$. In particular $\lambda_3\le z+2$ since each row has at most two odd entries. Suppose $\lambda_3\le\mu_2$. Then the skew diagram $\lambda/\mu$ is the disjoint union, in distinct rows and columns, of its top two row remainders and the lower diagram $\nu=(\lambda_3,\lambda_4,\ldots)$. The upper remainders carry only $W$, and $P$ acts, up to duality, on the lower factor alone.

Here is a verification of this last assertion. Use the adjoint model with the common kernel of $Z\to U$. In the standard skew Schur description of the $U$-highest multiplicity fill $\mu$ with its row labels. In the lower diagram every column already contains both $U$ labels above it, so every $Z$ there is killed by these two raisings by column alternation. The tableaux with $Z$ only below the two rows exhaust the kernel by the preceding $GL_3$ branching, using the order $U,Z,W$. The skew Schur space factors on disjoint diagrams since both row and column operations separate. The adjoints $Z\to W$ act on this subspace by replacement on the lower factor alone. Transpose back to get the assertion for coinvariants. If $z\ge2$ the lower factor is free over the two odd replacements by the first fact with $p=1$. A lower diagram of width at most one cannot contribute at such $z$.

## Resolving the last label

Use homological degree $r$ for the chains resolving $L$ on $N$. At fixed $r$, replace $N$ by the following cochain resolution on $M_K$. The first map is the product of the two $P$ operations and subsequent arrows are the ordinary cochain differential for the two odd abelian replacements:
$$
      N[2m]\longrightarrow
      M_K[2m+2]\otimes\det P^*
      \longrightarrow
      M_K[2m+3]\otimes\det P^*\otimes P^*
      \longrightarrow\cdots .
$$
Brackets specify physical $Z$ counts, with the determinant and symmetric factors recording the opposite weight shifts. In cochain degree $j\ge0$ use $\operatorname{Sym}^j P^*$ in addition to $\det P^*$. On a free exterior module the product identifies coinvariants with the simultaneous kernel, and the remaining sequence is exact in positive degrees. The second fact proves this here, including when $2m=2$ since only widths at least two occur in the starting space. The arrows commute in the graded sense with $\Delta$ and with $L$ modulo $K$.

For the calculation at each fixed $j$ separately, resolve $M_K$ by the ordinary chains $\Lambda^k K$, $0\le k\le2$. Positive homology vanishes in the indicated weights. In fact by [Kostant's theorem](../higher/kostant.md#the-finite-test) for $GL_3$, in positive degree the last weight is at least the second head weight plus two. This follows by moving row one or two of the shifted triple to the last position. The second head weight is at least seventeen, while the last weight here is $2m+2+j$. The operators $K$ commute with $L$ and with $\Delta$. Thus we can take $L$ homology on $M$ first at fixed $j,k$, leaving only $r=0$. No commutation of a lifted $P$ differential with the $L$ differential before taking $K$ coinvariants is needed.

For clarity, the counts also justify the range of all these resolutions. In cochain degree $j$, chain degrees $r,k$, the physical counts of $U,W,Z$ are
$$
               u+r+k,\qquad w-r-2-j,\qquad 2m+2+j-k .
$$
Total cohomological degree is $q+j-r-k$. At $21-h$ this gives
$$
 \begin{aligned}
 e&=4-h-(\ell-17)-m-q_c-j+r+k,\\
 \beta&=e+15-(\ell-m+r+k)
          =2-h-2(\ell-17)-q_c-j .                                  \tag{1}
 \end{aligned}
$$
The subtracted quantity in the first expression for $\beta$ is half the physical excess of $U$ over all other labels. In every path monomial $\beta$ is nonnegative. It counts omissions of $U,U$ singletons and the costs $p-2,p-1,p$ of paths of length $p$ with two, one or zero $U$ labels respectively, omitting the $U,U$ singletons from these costs. Thus $j\le2$ on this diagonal, $j\le3$ one degree later. At these positions $z+2\le15<17$ for the $M_K$ terms. The branching, exactness and ordinary homology tests therefore hold throughout the range needed. One may truncate the $P$ sequence above $j=3$ since higher terms start at least two degrees later. The same count before the resolutions, with $j=r=k=0$ for the excess, excludes $\ell\ge19$. All filtrations are finite at fixed spatial weight.

## The remaining diagonal

Set $r=0$ in (1). Filter by the total path costs and then by the number of odd labels on marked paths as in the [endpoint filtration](../endpoint.md#filtration-by-the-other-paths). The new $U,Z$ singletons are marks of cost zero. The leading lowering still removes one $U,U$ singleton, and a joining with a marked path at unchanged cost removes an odd tail from the marks. Hence the diagonal is unchanged. With $d$ ordinary $U,U$ doubletons and at most $\beta\le2$ holes the [four-plane bound](../skew4/) after restoring the top product gives
$$
                       \lambda_i\le3+d\qquad (2\le i\le5)
$$
before the marks. In this calculation the symmetric lowering quotient has the same associated relations as in the endpoint filtration since all the extra labels are spectators. The $U,Z$ singletons supply at most two exterior columns and at most $2m+2+j-k$ boxes. Other singleton marks contribute at most $\beta$ boxes. The remaining marked paths contribute at most $2(e-d)$ boxes since $p\le2(p-1)$ for $p\ge2$.

With no current the rows $2$ through $4-h$ must each reach nine before the spinor and vector strips. The deficit of these rows minus the available marked boxes is at least
$$
     (3-h)(6-d)-\big(2m+2+j-k+\beta+2(e-d)\big).                    \tag{2}
$$
At $h=1$ this is at least $3-k+2j>0$. At $h=2$ one has $\beta=j=0$, $d=e=2-m+k\le3$, and the only marks are the two possible exterior columns of $U,Z$ singletons. Even row two cannot reach nine. With one current $h=0$, $\beta=j=0$ and the same value of $d$ applies. Rows two and three together need $2(6-d)$ extra boxes. The current supplies two and the singletons supply at most $2m+2-k$, leaving deficit at least $4-k>0$.

At $h=0$ without a current, (2) is $6+2j-k-d+4(\ell-17)$. With $d\le4-m-j+k-(\ell-17)$ this leaves only $\ell=17,j=0,k=2$ and
$$
                             (m,d)=(1,4),(2,4),(1,5).
$$
For $d=4$ the estimate is an equality, so there are no holes. At zero holes the diagonal coefficients are polynomials in $D,s,Y$ with $Y=P^i U_i$ the [Pfaffian contraction](../higher/low.md#lifting-to-three-auxiliary-variables) of the traceless mixed columns. Here $P^i$ denotes the signed Pfaffians of the ordinary skew matrix $D$, unrelated to the preceding replacements. At degree $a$ in $Y$ this gives $a$ determinants and $d-2a$ exterior pairs before the single symmetric strip on $s$. Thus the sum of rows two through four above the top product is at most $3a+2(d-2a)\le2d$, strictly below $3d$. This also excludes zero holes at $d=5$ even with all four marked boxes.

In the remaining case $m=1,d=5$ two holes leave only two marked boxes, fewer than the three required. At one hole exactly three boxes are available, so rows two through four before the marks and after removing the top product must all equal five. Use the [one-hole lift and descent](../higher/low.md). At highest auxiliary degree $n$, the Pfaffian contraction at degree $a$ in $Y$ gives $a-1$ determinants, a symmetric power of $\Lambda^2 E$ of degree $5+n+2-2a$, and a horizontal strip on $s$. The third row of the paired-row partition in this symmetric power is at most $\lfloor(7+n-2a)/2\rfloor$. Hence the fourth row after the strip is at most
$$
                        a-1+\lfloor(7+n-2a)/2\rfloor
                               =\lfloor(5+n)/2\rfloor .
$$
This forces $n\ge5$. But $3n>5+2$, so the [two-divisor and binary calculation](../higher/low.md#the-two-possible-poles) removes the highest auxiliary coefficient. That step uses only the doubleton degree and works with arbitrary spectator colours and spatial types. Descending in $n$ proves vanishing.

This excludes every tested diagonal. Taking the filtrations and the endpoint exact sequence back proves the asserted second-family vanishing.
