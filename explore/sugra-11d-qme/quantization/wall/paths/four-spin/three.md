# Four spinors at three vector arguments

**Scope.** Retain only the orthogonal covariants with first column of height at most eight. For a longer first column Hodge conversion introduces the determinant character, so the tests below alone do not prove surjectivity on every chiral coefficient.

The [finite-rank gauge comparison](finite.md) also holds with $h=3$. Here $q=13$ skew arguments accompany the four ordered spinors, and the kernel test is in degree fourteen. As before, this concerns $d_g$ at each fixed spinor order. We retain the first joining maps on both resolution families.

## The degree-zero generator

Keep the notation $p=(u+v)/2$, $b=(u-v)/2$, and $d=17-2p$ for the number of pairs removed. If $b\le2$, the previous raising bound applies unchanged. The other possibilities with $8\ge u\ge v$ are
$$
           (u,v)=(6,0),(7,1),(8,2),(8,0).
$$
For $(6,0)$ the fourteen singletons have maximum spin one by exterior duality on the fifteen singleton variables. For $(8,0)$ the twelve singletons and one doubleton have maximum spin three. Neither has the required spin.

Write $x,Y,Z$ for a singleton, doubleton and triple, and $D$ for the two-form. For $(7,1)$ the only type is $x^{12}Y$. For $(8,2)$ the types are
$$
                     x^{12}D,\quad x^{10}Y^2,\quad x^{11} Z.
$$
A positive additional derivative on $D$ makes that current a spectator in the [dual raising proof](finite.md#surjectivity-of-the-dual-map). The bound for the undifferentiated count $s=0$ is then sufficient, since $n=12$, $L=4$, $d=7$. Thus only the undifferentiated $D$ in the display needs a calculation.

All remaining spatial polynomials have degree fourteen on five directions. Test weight $(3,3,3,3,2)$. This detects every subrepresentation since each partition of fourteen on at most five rows dominates that balanced weight. In the two head indices use the full weight-three space for spin, with weights $1,0,-1$ on the species $11,12,22$. Adjoin the ordinary raising operator $2\to1$ to the test. Only its kernel at this weight is required.

In the [calculation](three.py) each open word with $k$ spatial labels has two ordered head labels. Sum its two orientations, with sign $(-1)^{k+1}$ for the reverse, when using one end for a join. For a pair of words bring them next to each other with the graded permutation sign. Contract the last head of the first with the first head of the second, using the alternating form equal to one on $1,2$. Concatenate their spatial words by exterior multiplication and put the remaining heads in order by the same reversal rule. Both orientations of an equal-head odd word are included. For the two ends of a single word use just its given order with the same alternating form to form the closed trace. Using the trace itself as basis here avoids any normalization choice for $D$. Distinct removed pairs are ordered in taking the power of the operation, which gives the common factorial of that power.

The total number of spatial letters in paths and traces of length at least three never decreases. First test the part of weight zero for this count. This gives the first two rows of the [ranks](three.log). After those coefficients vanish, allow the count to reach four for the remaining triple. This permits its joining to a singleton and the closing of the resulting fourth trace.

| $u,v$ | Source | Pairs | Inputs | Pairing rank | With raising |
|---|---|---:|---:|---:|---:|
| $7,1$ | $x^{12}Y$ | 9 | 6 | 6 | 6 |
| $8,2$ | $x^{12}D,\ x^{10}Y^2$ | 7 | 165 | 162 | 165 |
| $8,2$ | $x^{11} Z$ | 7 | 84 | 80 | 84 |

All entries are integers before taking ranks modulo $1009$. This proves injectivity on the required isotypic component in characteristic zero.

## The tail

In the other resolution family $b\ge3$ and the excess is $b-3$. The first row $18+t$ can obtain at most fifteen units from $11,12$ singletons. With $v+1$ entries in the third row and $t$ tail entries the other singletons supply at most $v+1+t$ further first labels. For $(8,0)$ one doubleton is possible but adds at most one first label. Only $(8,2)$ survives and it requires equality with all singletons.

Use three even heads and one odd tail $\tau$. Write $X_{ij}$ for the corresponding odd singleton columns and $B$ for the commuting column with endpoints $1,\tau$. By the [highest-weight calculation](../determinant.md#the-two-colour-spaces) a highest coefficient of shape $(18+t,9,3,1^t)$ has the sole distribution
$$
                     X_{11}^5 X_{12}^5 X_{13}^3 X_{22}^2 B^t .
$$
Indeed all entries of the third head and tail must be paired to the first head. The second head has four remaining positions. The superscripts on the odd columns count exterior factors, with arbitrary spatial coefficients.

For $t>0$ the outgoing map removes one first head and one tail. It is the unique linear extraction on this cover, up to a nonzero scalar. Minimality and exactness give nonzero since no other target in the preceding homological degree fits inside the source shape. Test the coefficient of a $12$ doubleton, with just one vacancy in the $X_{12}$ column and with the other columns unchanged apart from the loss of one $B$. The only source pairs that singleton with a $B$. Its two other ends give the $12$ doubleton. Pairing on $1,\tau$ and projecting modulo lowerings factors through the true extraction by Pieri, as in the [two-spinor calculation](../spin-kernel.md#the-two-excess-two-cases).

Identify $\Lambda^4$ and $\Lambda^3$ columns with one and two holes by the spatial volume. Write $F_{kl}(B)$ for the two holes on $X_{13}$, suppressing $X_{22}^2$ as a spectator. With $Y_{ij}$ the skew entries of the doubleton, zero in the highest quotient requires
$$
        Y_{ij}\partial_{B_j} F_{kl}
           =A_{[ikl]}+B_i G_{kl}+B_k H_{il}-B_l H_{ik} .         \tag{1}
$$
The derivative is paired with the second direction of $Y$. On the right, lowering $2\to3$ on a full $X_{12}$ gives the alternating three-hole tensor. Lowering $2\to\tau$ or $3\to\tau$ gives the terms with $B$. These exhaust the possibilities. Lowering the first head requires another $X_{11}$ to retain its full column, and producing the $12$ doubleton by lowering would require a zero $11$ doubleton. All signs or nonzero scalar factors of the lowerings are allowed in the unknown coefficients.

At any given $B\ne0$ choose coordinates with just the first entry of $B$ nonzero. In (1) take distinct $k,l$ away from that direction, and set $i=k$ and then $i=l$. The right side vanishes. Varying $Y$ proves that every directional derivative of $F$ vanishes on this pair of directions. In basis-independent terms $\partial_v F(B)$ lies in $B\wedge E$ for every $v$, where $E$ is the space of the column entries. By homogeneity $t>0$, so $F(B)$ itself lies there. Locally write $F=B\wedge W$. Differentiation now gives $v\wedge W=0$ modulo $B$ for every $v$. Since the quotient by $B$ has dimension four this forces $W$ to vanish modulo $B$. Thus $F=0$, proving injectivity on all positive tails.

At $t=0$ the map is to $(15,9)$ from $(18,9,3)$. It pairs three first heads with three third heads. More precisely test the third power of the alternating contraction on $1,3$ and then the highest projection on heads $1,2$. The three pairs have type $(3,3)$ on three heads. The two removed rows of three boxes have disjoint columns, and their skew Schur function is the product of two third symmetric powers. Hence this extraction has multiplicity one and the test is a scalar multiple of the true map. In the weight-three output let $R$ replace $2\to1$ and $L$ replace $1\to2$. On the weight-three space of spin $3+j$ the operator $LR$ has eigenvalue $j(7+j)$. The replay multiplies by $j(7+j)-LR$ successively for $1\le j\le9$ until the raising operator is zero. There are at most twelve output paths. This gives the highest projection up to a nonzero scalar.

The spatial degree here is fifteen. On the balanced weight $(3,3,3,3,3)$ there are ten assignments of the three $X_{13}$ and two $X_{22}$ directions. The projected test has [rank ten](three.log), completing the tail calculation. Hence the degree-zero generator controls all possible kernel classes at degree fourteen, and its injectivity proved above gives the assertion by the [same exact sequence](finite.md#surjectivity-of-the-dual-map).

Run `python3 -IB three.py | cmp - three.log`.
