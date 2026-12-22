# Two spinors at determinant order nine

In the [Clifford evaluation kernel](../clifford.md), take total degree twenty-three and derivative weight $45+h$ with $h$ positive vector arguments. In the associated graded for $f=m-l$, the Clifford degree is $2m$ and $l$ is the order in the second spinor momentum. Only odd $f\le5$ enter the scalar spin trace of the one-loop derivative. The effective gauge degree after the two spinor slots is $21-h$.

The evaluation kernel has zero cohomology in total degree twenty-three. We prove this first modulo $f\ge7$. The [two highest Clifford grades](high.md) complete the kernel calculation. The kernel statement holds on the full vector complex. A reflection-odd pure input still requires a separate check before using the full conclusion in the coupled equation. To solve through seven vectors by this argument keep the outgoing equation through eight. The [first resolution family](../spin-kernel.md#resolving-the-covariants) at seven vectors reduces to the following point coefficients, where $E$ is the space of the five first-jet directions:
$$
         (\det E)^2\otimes\operatorname{Sym}^2(\Lambda^2 E),
                \qquad (\det E)^3 .                                  \tag{1}
$$
Both have $f=5$. The [seven-vector calculation](../seven-transport/) removes them. The [second family](second.md) is excluded at every symbol order independently of first-jet insertion.

## The high Clifford degrees

Take positive gauge splitting first, filtering by $m$. At $m>8$ the entire formal module is in the kernel. A monomial with $x$ singletons, $b$ triples, $c$ quintuples and $s,r$ two-form and four-form cycles has
$$
 m=x+b+c,\qquad 21-h=x+3b+5c+2s+4r,\qquad x\le5,\quad c\le1 .
$$
In particular $3m-10\le21-h$. The [strip test](first.py) uses initial width at most $\mathbf1_{x>0}+b+c+s+r$, then one horizontal strip for the spinor momentum and one for each vector and cycle. A coefficient at the point needs fifth row at least nine, since the upper vector polarizations move to the target side of the tensor product. If the width is below nine and fewer than five strips occur, this is impossible. The only case left is $m=9,h=4,x=5,b=4$ without cycles. Testing one vector of order one or two gives width at most seven and four arbitrary strips. Hence the contraction is zero. Cartan's identity and [generation by linear and quadratic fields](../README.md#the-three-terms-in-total-degree-twenty-one) give vanishing of the transport cocycle. Apply this argument at each $m$ on the successive quotients, with the vector differential included throughout.

## First-family symbols

Use the [resolution and insertion comparison](../spin-kernel.md#separating-the-first-family) for the shape
$$
       (17+t,17-2m,1^t),\qquad t\ge0,\qquad
       e+2s+4r=4+m-h .
$$
Here $e$ is the sum of length minus one over open paths. Take the filtration by closed cycles, followed within each term by the vector filtration. On the gauge calculation take splitting and the first-jet insertion before the joining differential. A fixed set of cycles is a tensor factor in the associated complex, with the Lie derivative retained when taking vector cohomology.

Use the [reflected order](../spin-kernel.md#positive-symbol-orders) $1,\tau,2$, with $1,2$ even and $\tau$ odd. For the positive-order calculation write $A,B,C$ for the raisings $2\to1,\ \tau\to1,\ 2\to\tau$, respectively. After removing $X_{22}$ and the second momentum write
$$
       x=X_{11},\quad \theta=X_{12},\quad b=B_1,\quad c=B_2
$$
for the remaining singletons. In this calculation $b,c$ are commuting columns. They no longer count triples and quintuples. Write $D,U,V$ for the doubletons with labels $12,1\tau,2\tau$. Here $D$ is the open skew doubleton, distinct from a metric current.

We show that only $l=0,m=5$ is needed in the tested degree. Use the two filtrations of the raising complex with the dual insertion $\zeta_i\partial_{X_{22,i}}$, where $\zeta$ is the second momentum. The first-jet index is paired with the derivative. The [same homological argument](../spin-kernel.md#positive-symbol-orders) works also when $m$ is small, as follows.

* At $m=0$ there is no first-family cochain in the required spatial type. At $m=1$ none has $t\le1$. This is the [unreflected count](first.py) with singleton exponents at most five on each even pair. Thus the potentially incoming higher arrow from raising degree one has positive head difference $2m-3+t$. The separate higher cohomologies on the full singleton algebra vanish by the opposite matrix units, also in artificially extended columns down to $l=0$.
* After removing $X_{22},\zeta$, a separate $C$ cohomology in positive degree $j=l$ requires $t=15-2m$ and $e\ge7+t$. Only $m=6,t=3$ or $m=7,t=1$ are possible. In the first case $h=0$ and only five $x$, five triples and a symmetric $c$ column can occur. They supply at most $5+15+9<45$ indices. In the second case $h+2s+4r\le3$. The $c$ column and the cycle and vector derivatives give at most four strips. At most five longer $11$ words, one singleton column and one current give width at most seven. There is no separate $B$ cohomology by the opposite matrix unit.
* For the remaining degree-one quotient take the weight $(17+t,t+1,16-2(m-1))$ before the root shift. If $2m-1+t$ exceeds the number of $x,\theta$ factors then $A$ surjects as in the earlier calculation. The [full list](first.log) after this test has $m=4$. Most entries are killed by $B$ because $x^5\theta^5$ is saturated, with no tail on a longer word except possibly $U$, on which $B$ gives zero. The notation $x^5,\theta^5$ denotes the exterior top products.

For the last test the three exceptions have $h=4$. Their images under $B$ lie in
$$
            x^5\theta^5 D^4 b^2 c,\qquad x^5\theta^5 D^4 b c .
$$
On the first space every coefficient comes from $A$ on $x^5\theta^5D^4 b c^2$, by the positive weight of the $b,c$ doublet. On the second, the alternating part of $b c$ is absent. Indeed it gives a single exterior pair, so the width before four vector strips is at most $2+4+1=7$. The symmetric part comes from $A$ on $x^5\theta^5D^4 c^2$. In either case the preimage is killed by $B$, hence is a $B$ image by the opposite matrix unit. Since $A$ commutes with $B$ and $A=BC+CB$, the original coefficient belongs to $\ker B+\ker C$. This proves the necessary degree-one assertion.

For clarity, the enumeration at raising degree $j=0,1$ uses a longer word list with counts $i_1,i_2,i_\tau$ of the three endpoint labels. With exponents $a,k,u,v$ on $x,\theta,b,c$, the three weights impose
$$
 2a+k+u+i_1=17+t,\qquad u+v+i_\tau=t+1,\qquad
                 k+v+i_2=16-2(m-j).
$$
The two exterior powers have lengths at most five. In the determinant test replace each vector by a closed four-form using the volume. This gives the rectangle $(9+h)^5$, two symmetric strips of lengths $u,v$ and a free strip for each vector and current. The code uses the row bounds after deleting any number of these strips. At $l=0$ no odd $m<5$ remains except $m=3,h=4$. Its only distribution is $x^5\theta^5 D^3 b^u c^2$. In the quotient by lowerings it is zero. Replace one $D$ by $U$ and apply the lowering $\tau\to2$. The additional term on $b$ meets the saturated $\theta$ and that on $c$ contains the removed $X_{22}$. This proves the symbol assertion.

## The joining calculation

We now work at $m=5,l=0$. Use the quotient by lowerings in the reflected order. At fixed $t$ this gives the highest multiplicity by the orthogonal decomposition on endpoint tensors. The insertion from $l=1$ amounts to multiplying by $X_{22}$ in that quotient. Indeed this multiplication commutes with the lowerings. Its component on the two shapes is nonzero already on endpoint tensors. Dually remove two labels $2$ from a highest tensor of the target shape. The removal commutes with all raisings since no raising produces $2$. There are six such labels, and at some pair of positions extraction is nonzero. By the two-box Pieri rule this tests the actual insertion up to a nonzero scalar. Thus division by $X_{22}$ may precede the lowering quotient.

The mixed cap removing a $1$ and a $\tau$ respects the quotient. Their two orders have opposite signs, so replacement $1\to\tau$ preserves the cap, and neither lowering to $2$ can create one of the two contracted labels. It does not act on $X_{22}$. At each $t$ there is only one possible outgoing first-family arrow before the path specialization. The cap therefore tests that arrow up to a scalar by the [cover comparison](../determinant.md#which-joining-map-is-tested). At each pair of adjacent levels the tested rank is a lower bound on the actual rank, including after passing to the insertion quotient. The tested arrows square to zero by the odd contraction rule. These arguments use the $l=0$ subcomplex. On the insertion-cohomology page every class in the tested degree has a representative at $l=0$. The induced joining on this row modulo insertion suffices for a support bound on later pages.

Filter by the total number of letters in paths of length at least three, keeping the smaller numbers first. Only the joining of two singletons preserves this number. In this differential the longer paths are spectators and their lengths stay fixed. The [reflected enumeration](first.py) gives at most two longer paths of odd length in every required distribution. We may label those paths before imposing their permutation symmetry. The following lowering calculation is the reason that one ordinary skew matrix suffices.

### Eliminating two lowerings

For each path count its number of first labels minus one. The total is five, since the endpoint weights satisfy
$$
       \tfrac12\big((17+t)-(t+1)-6\big)=5 .
$$
Every singleton contributes at most one, and at most five $x$ occur. Every even-length path contributes at most zero. Each odd longer path contributes at most one. Thus the deficit from the maximum is precisely the number of odd longer paths. This is true also at the adjacent joining degrees, with the same longer paths.

If that number is zero, neither lowering $1\to 2$ nor $1\to\tau$ can have image at the required weight. Otherwise distinguish one odd longer path. In its symmetric endpoint square take the vector $11$. Under $1\to2$ and $1\to\tau$ its successive images through degree two are a basis, with labels
$$
                         11,\quad 12,\ 1\tau,\quad 22,\ 2\tau .
$$
The even and odd lowerings commute and the odd one squares to zero. The displayed basis is free on $11$ through two lowering steps. In the quotient move each lowering on this path to the other factors with the tensor-product sign and opposite coefficient. This gives a unique representative with $11$ on the distinguished path. Indeed the inverse reduction on a monomial in the two lowering operators applies that same monomial with reversed order and the antipode signs on the other factors. It kills the two diagonal actions. Relations of degree three in the distinguished path would require a deficit of at least three and so do not enter. This argument holds at every weight with the same deficit. The lowering $\tau\to2$ preserves this quotient by the matrix-unit commutators, fixes $11$ and acts on the remaining factors.

### The last lowering

Use the action of $\tau\to2$ to identify its quotient with its image, now in weight $(17+t,t,7)$ in the order $1,\tau,2$. This image is also the kernel of the same operation in that weight. On singletons it sends $b$ to $\theta$ and fixes $x,c$ in the sense of having zero differential there. On longer paths other than the distinguished one it is the ordinary odd replacement. Its cohomology could have only $x,c$ and longer $11$ words, by the singleton contraction and the opposite matrix unit on longer paths. These supply at most $10+4$ first labels, less than $17+t$.

Consequently we may resolve its kernel by applying the replacement further, at degrees $j\ge0$ and weights
$$
                             (17+t,t-j,7+j).
$$
This is an exact resolution at positive $j$, with the distinguished word still fixed. The singletons-to-doubleton joining anticommutes with that operation. Take the joining cohomology first, so at homological test position $j$ the excess must be $9-h-2s-4r-j$. A joining that uses $c$ decreases its power. Filter by that power, keeping higher powers first. At unchanged power the only nonzero joining is, up to a common nonzero coefficient,
$$
                  D_{ij}\,\partial_{\theta_i}\partial_{b_j}.          \tag{2}
$$
The $x,b$ joining leaves equal heads on a doubleton, and $b,b$ gives zero by symmetry of the two commuting columns against the exterior pair. There is one orientation of $\theta$ with contracted label $1$, giving (2). At the last $t$ no spurious outgoing term occurs. The index $t$ equals $j$ plus the total tail count, so (2) already vanishes at $t=0$.

### A six-dimensional skew matrix

Divide by the top product $\theta^5$ and write omissions as exterior variables dual to $E$. Then (2) is the Chevalley–Eilenberg differential of the abelian column algebra $\operatorname{Hom}(\mathbb C,E)$ on
$$
               \operatorname{Sym}\big(\Lambda^2(E\oplus\mathbb C)\big)
$$
with blocks $D,b$. For $d$ doubletons $D$, $k$ factors $\theta$ and $u$ factors $b$, use [Kostant's theorem](../higher/kostant.md#the-finite-test) on the paired-row partitions
$$
 \lambda=(\lambda_1,\ldots,\lambda_6)=(z_1,z_1,z_2,z_2,z_3,z_3),
                   \qquad z_1+z_2+z_3=d+u .
$$
The shuffle has length $5-k$. Its one omitted row is $k+1$ and its final weight equals $u+5-k$. Hence $\lambda_{k+1}=u$. Restoring the determinant from $\theta^5$, the spatial rows are the five entries
$$
                 \lambda_i+1-\mathbf1_{i>k+1},\qquad i\ne k+1 .
$$
In particular $z_1\le 9+h$ whenever the rectangle is possible, since at least one of its two rows is retained.

For the other nonsingletons write $W$ for their list, with lengths denoted by $p$ and label counts $i_1,i_2$. At $c$ power $v$ the enumeration uses
$$
 \begin{aligned}
        d&=9-h-2s-4r-j-\sum_{p\ \mathrm{in}\ W}(p-1),\\
        a&=5+v+|W|-i_1,\qquad k=7+j-v-i_2-d .
 \end{aligned}
$$
Add the exterior powers from $x^a,W$, the symmetric strip of length $v$, and the vector and current strips. At the last step before adding the external arguments we can enlarge $\operatorname{Sym}^v E$ to $E^{\otimes v}$ for an upper bound. The [enumeration](first.log) tests $0\le h\le12$ since $e+2s+4r=4+m-h$ and $m\le8$. There are no four-form cycles. The spatial type $w$ below excludes the current factors.

| Vectors $h$ | Two-form cycles $s$ | Profiles | Types bounded | Largest $w_1$ | Smallest $w_5$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 2 | 3 | 3 | 4 | 2 |
| 4 | 1 | 7 | 9 | 5 | 1 |
| 5 | 0 | 30 | 44 | 6 | 1 |
| 5 | 1 | 3 | 3 | 4 | 2 |
| 6 | 0 | 7 | 9 | 5 | 1 |
| 7 | 0 | 3 | 3 | 4 | 2 |

## Transport

Filter by the derivative degree on the open-path coefficient after taking its gauge cohomology. A nonlinear vector field lowers that degree, so only the linear action on this coefficient remains, with the full Lie derivative on the cycles. The filtration by closed cycles was taken on the total first-family complex, so no equivariant splitting of the cycle filtration on cohomology is needed.

In the first three rows, one vector of order at most two and the currents supply width at most $w_1+2+s\le8$ before at most four arbitrary horizontal strips. Thus every closed cochain vanishes by the polynomial insertion test. At six vectors apply the [six-vector theorem](../eleven-six/) since $4\le9-w_1\le9-w_5\le8$. In the remaining rows the three types are precisely those in (1). The [five-vector test with a current](current.md) eliminates that row. For the seven-vector test $\operatorname{Sym}^2(\Lambda^2 E)$ has types $(2,2)$ and $(1,1,1,1)$. The required complementary weights of (1) are
$$
                       (7,7,7,5,5),\quad (7,6,6,6,6),\quad (6^5).
$$
Apply the [seven-vector theorem](../seven-transport/) to all three. At $h=8$ there is a distribution before the joining, but none on the resulting page. At larger $h$ the tested degree is empty.

## Passing to actual spinor coefficients

At each fixed $f$ use the [mapping cone](../spin-kernel.md#separating-the-first-family) of the first-family chain map to the kernel at $m\le8$. Filter that cone by $m$ with the vector differential included. The [second-family calculation](second.md) gives zero in total degree twenty-three on each successive quotient. Higher resolution families start at effective gauge degree twenty-five. Thus the first family surjects on the required total cohomology. The bounds above make that group zero. The quotient with $m>8$ and then the finite filtration by $f$ give the assertion. The order-two transpose projection at symbol level and its lift preserve these calculations.

For an actual degree-twenty-two cocycle with closed formal reflection-even restriction $P$, take any skew-adjoint formal lift $Z$ of its quadratic spinor component. An unlifted pure odd coefficient contributes only $m=7,l=0$ to the spinor bracket by the [chirality calculation](../clifford.md#which-grades-enter-the-hexagon). Thus $d_S Z+\beta P$ is in the kernel modulo $f\ge7$ and is closed by the [semidirect identities](../spin-contact.md#why-the-identity-is-formal). Subtract the kernel primitive from $Z$. Then $T(P,Z)$ is formally closed and evaluates to the reflection-even contact, since higher $f$ gives zero scalar trace. When $P$ contains a fourth trace in every monomial, the [two metric projections](contact.md) are boundaries.

Run `bash replay.sh` here for the profile calculation, or `bash replay.sh --current` to include the one-current test at both primes.
