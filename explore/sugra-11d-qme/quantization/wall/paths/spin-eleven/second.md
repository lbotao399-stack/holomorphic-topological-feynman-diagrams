# Exterior multiplication at determinant eleven

Use the [second Clifford family](../spin-ten/second.md#colour-maps-and-their-comparison) in gauge degree $q=25-h$ after two spinors, at spatial weight $55+h$ with $h$ positive vector arguments. Let $s,R_4$ count the two- and four-form currents, of combined degree $q_c=2s+4R_4$. For relative momentum order $l$ and Clifford degree $2m$ keep $g=m+l$ fixed, odd and positive. On this family
$$
 0\le m\le\min\{g,8,\lfloor(g+5)/2\rfloor\},\qquad
 q=17+m+e+q_c ,
$$
where $e$ counts the letters beyond the first in each open path. We need both the mixed cap and multiplication by a fresh skew pair. The endpoint comparison must include $m=7,8$.

## Simultaneous resolution of the last label

Use two even head labels $U$, two odd tail labels $W$ and one last even line $Z$. Take the algebra $M$ of open paths with these endpoint labels. Let $\mathfrak a$ consist of replacements with image in $Z$ and zero on $Z$, with even part $K=\operatorname{Hom}(U,Z)$ and odd part $P=\operatorname{Hom}(W,Z)$. On writing $R$ for the superspace with even part $U$ and odd part $W$ this is the abelian Lie superalgebra $\operatorname{Hom}(R,Z)$.

Use its cochains on $M$ in total $Z$ weight $2m$, tensor with the character
$$
    \det K\otimes\det P^*=(\det U)^{-1}\det W=\operatorname{Ber}(R)^{-1}
$$
and subtract two from the cochain degree $a$. This character is trivial on mixed replacements and on the scalar identity in $\mathfrak{gl}(R)$. Since $\Lambda^{2-k}K^*\otimes\det K=\Lambda^k K$, the terms have
$$
 0\le k\le2,\qquad j\ge0,\qquad a-2=j-k,\qquad
 z=2m+a=2m+2+j-k
$$
with factors $\Lambda^k K,\operatorname{Sym}^j P^*,\det P^*$ and physical $Z$ count $z$.

For a transposed endpoint partition $\lambda$, the untwisted cohomology at $a$ is $S_\nu R$ exactly when
$$
 \lambda_{a+1}=2m+a,\qquad
 \nu=(\lambda_1+1,\ldots,\lambda_a+1,\lambda_{a+2},\lambda_{a+3},\ldots).
$$
Otherwise it is zero. For ordinary $R$ this is Kostant's formula with $Z$ first. Moving entry $a+1$ to the front subtracts $a$ there and raises the preceding $a$ entries by one. To pass to the superspace, before twisting each term at fixed $Z$ weight is a homogeneous polynomial functor of $R$. The cochain generators are in $R\otimes Z^*$, and the differential just replaces one tensor entry by $Z$ and places its former label in the exterior cochains. Take the multilinear part on a sufficiently large ordinary space. This gives a complex of permutation modules. Taking its summands on signed tensor powers of $R$ is exact by semisimplicity in characteristic zero and gives precisely the super cochains, including symmetric powers on the odd generators. This proves the formula with the mixed action.

Set $W=U^*$ under the diagonal ordinary group. Use chains $\operatorname{Sym}^r L$ of the three symmetric lowerings $L:U\to W$. They act also on the $\mathfrak a$ cochains, replacing a head by a tail there and increasing both $j,k$ by one. Select total character $(\det U)^\ell$, $\ell\ge17$. After twisting, the two necessary conditions on the preceding formula are
$$
                   \nu_2\ge\ell+2,\qquad \nu_3\le2 .
$$
The first follows since the odd labels and lowering chains are polynomial in $U^*$ and the twist contributes $(\det U)^{-2}$. The second is the two-even two-odd hook bound. For $0\le m\le8$, the case $a<2$ has $\nu_2\le2m+a\le17$. For $a>2$ one has $\nu_3=\lambda_3+1\ge2m+a+1\ge4$. Thus just $a=2$ remains, with no degree shift.

The [hook character calculation](../higher/translation.md#removing-one-column) gives freeness over the four odd lowerings, hence no positive homology for the three symmetric ones. The [endpoint sequence](../endpoint.md#taking-a-quotient-before-the-joining-map) then gives
$$
                 0\longrightarrow H_\ell\longrightarrow C_\ell
                    \longrightarrow H_{\ell+1}\longrightarrow0
$$
with $H_\ell$ mixed highest and $C_\ell$ the symmetric-lowering quotient. The skew anticommutator still acts by $|\nu|>0$ since the twist has scalar weight zero. At $\ell=17$ the highest condition requires
$$
 \nu=(19+b,19+c,2^c,1^{b-c}),\qquad
 \lambda=(18+b,18+c,2m+2,2^c,1^{b-c}),\qquad b\ge c\ge0 .
$$
Indeed the tail has ordinary shape $(b,c)$, paired against the same two-row shape in the head part after the determinant shift. The multiplicity is one.

## The two differentials

Use the mixed cap $\Delta$ on $U,W$ with radical $Z$ and the insertion $X_{ZZ,i}\partial_{\zeta_i}$ paired over spatial labels, with $X_{ZZ}$ the exterior singleton and $\zeta$ relative momentum. Both commute in the graded sense with the last replacements. They preserve the lowering comparison with its total signs. The cap passes to the symmetric-lowering quotient and its restriction to $H_\ell$ gives the highest projection.

The insertion has nonzero coefficient on every allowed generator arrow. Before evaluating on paths take ordinary $R$ of large dimension with basis ordered $r_1,r_2,Z,r_3,\ldots$. In the extremal tensor for this order of shape $\lambda$ put the cochain $r_1\wedge r_2$ with the two dual $Z$ factors. It is harmonic. Replacements into $Z$ either duplicate a cochain label or kill the extremal tensor, and the two reverse replacements raise into the preceding rows and kill it. Adjoin two $Z$ labels to row three. The target still fits under row two, as $2m+4\le18$. Its corresponding harmonic tensor has nonzero projection on the old extremal tensor with these two fresh positions fixed to $Z$. Indeed in the row-ordered tableau the only column antisymmetrizations preserving the old row contents and the prescribed pair are the identity on those columns, and row symmetrization has positive coefficient. Both cohomology spaces have the same $\nu$. The nonzero scalar on $S_\nu R$ therefore remains nonzero after signed specialization by the multilinear argument above.

The [true exterior insertion and the cap comparison](../spin-ten/second.md#colour-maps-and-their-comparison) now apply. Normalize insertion successively at fixed $b,c$. Comparison of the old contracted pair before and after insertion gives a cap ratio independent of $m$. The [diamond proof](../spin-ten/second.md#compatibility-around-a-diamond) compares each minor of the simultaneous test with the genuine minor, including zero cap ratios. Thus vanishing for the tested highest complex suffices. The endpoint sequence reduces this to $C_\ell$ at the same total index successively for $\ell\ge17$, since the last map raises that index by one.

## Extending the momentum complex

On the full cochains and chains the effective degree and nonnegative budget are
$$
 \begin{aligned}
 q&=\ell+m+e+q_c+j-k-r,\\
 \beta&=q-19-2(\ell-17)-q_c-j .
 \end{aligned}
$$
Indeed the physical head count minus the tail count is $2\ell+k+j+2+2r$. Subtract half the head excess over all other labels from $e+15$. This gives the number of omissions among the fifteen head-head singletons plus the sum of $p-n_U$ over other paths of length $p$ and head count $n_U$. It equals $\beta$. All filtrations below are finite at these spatial weights. In particular $l$ and the number of physical paths are bounded by the derivative weight. The character condition bounds $r,k,j$.

At fixed $g$ extend to all $m\le g$, using zero for negative physical counts. First add the larger columns, which form a subcomplex, then the negative columns, which form a quotient. Thus besides vanishing in degree $25-h$ on the extension it suffices to exclude the upper subcomplex at $26-h$ and the negative quotient at $24-h$. On both edges first filter by $m$ so the relative strip of length $l$ is retained.

### Negative edge

Write $m=-d<0$. Take the $\mathfrak a$ cohomology first. Now $a=2d+z$. The condition $\nu_3\le2$ implies $z=0,1$, since at $a\ge3$ it requires $\lambda_3\le1$. Also $\lambda_3=0$ for $a=2$. Take the symmetric-lowering homology as above. The two possible highest characters $y=\ell,\ell+1$ bounding the quotient give
$$
 \lambda=(u,v,1^t),\qquad
 \begin{array}{c|c|cc}
 z&t&u&v\\\hline
 0&0\le t\le a-2&y+2d-1&y+1+t\\
 1&t\ge a-1&y+t&y+2d
 \end{array}
$$
by substituting the two tail column lengths of $\nu$. Hence $u+v-t=2(y+d)$. Read this shape with two even and one odd colour. The fifteen head-head singletons give
$$
 26-h-\ell-q_c-d-z=e\ge y+d-15,
 \qquad h\le5,\quad d\le3,\quad\ell\le20 .
$$
For longer paths of total excess $e$ let $i_1,i_2,w$ be their two head counts and the odd count. Write $A,B,C$ for the numbers of the three kinds of head-head singletons. Their exterior columns have lengths at most five. The other singleton strips have lengths
$$
       u-2A-B-i_1,\qquad v-B-2C-i_2
$$
of sum $t-w$. Use the open paths, these columns, both strips and the spinor strip. The [enumeration](secondary_bounds.py) retains 105 profiles before the passive tests of [the first family](first.md#spatial-bounds), and none after them. Relaxing the lower bound $l\ge d+1$ to $l\ge0$ with the exchange parity does not affect this exclusion.

### Upper edge and the full extension

Take the leading differential for increasing $j$. This leaves the $K,L$ chains and the two path operations. The action of $L$ on an auxiliary cochain raises $j$ and drops out. At the upper edge the relative strip remains. At most ten head-$Z$ singletons and five $Z,Z$ singletons occur. Each other $Z$ costs at least one budget unit. Thus
$$
               2m\le z\le10+\beta+\min(5,\beta)\le22 .
$$
Test $m=7,8$ with $l=0,1$ respectively, then $9\le m\le11$ with every strip of the required parity.

On the full extension at fixed $j$ take the insertion first. Contract one $X_{ZZ}$ back to a momentum. Its anticommutator with insertion is the sum of the momentum and $X_{ZZ}$ degrees, and the homotopy preserves $g$ and the prescribed weights. The other operators descend through the ideal of $X_{ZZ}$. Thus just $l=0$ with no $X_{ZZ}$ remains. In this case
$$
                 m=g\text{ odd},\qquad 2m\le10+\beta\le16.
$$

## Spatial and colour calculation

Use the [marked differential](../spin-ten/second.md#the-marked-differential). Take least marked cost first, then least scalar degree in the trace column of mixed singletons. The head-$Z$ singleton and the $K$ chain count as marks of cost zero, the latter a length-zero word with a tail and a $Z$ label. Both are exterior. At fixed cost and trace degree the rectangular action replaces one tail by a head and adds one spatial letter. In particular the $K$ chain maps to the head-$Z$ singleton by this action. The $j$ passive factors carry $\operatorname{Sym}^j W$ for the diagonal special linear group. At the upper edge the $Z,Z$ singletons form a passive exterior column.

Write $H$ for the omissions among the fifteen head-head singletons. Use the paired partitions on the eight spatial and traceless directions with the shuffle, restored spatial determinant cube and colour weights of the preceding marked differential. The skew degree minus $r$ is
$$
 q-\ell-j-m+k-q_c-\sum_{\text{physical marks}}(p-1).
$$
Since $H\le7$, omitting both members of the first pair before selecting any of the five spatial positions is impossible. Hence the first paired length is at most $N-2$ for $N=11+h$. The spatial bound adds the exterior columns of the marks, with two columns of length at most five for the head-$Z$ singletons. For each current include its potential column and a nonempty horizontal strip. A divergence-free vector has a three-box potential column and one momentum strip. Keep both the fixed relative strip and the free trace strip. Compare with the [passive vector weights](first.md#spatial-bounds), including the smaller strict degrees from linear cohomology. The [support calculation](secondary_bounds.py) excludes the entire upper edge. On the full extension only the following positions remain. The support column counts necessary intermediate weights with the current potential columns attached, before imposing the full colour and permutation conditions.

For $h=0$ with two-form currents use the [constant-jet test](first.md#the-remaining-currents) on the actual open gauge cohomology at fixed cycle count. Thus the open targets are the complements of $(s-i,s-i,i,i,0)$, $0\le i\le\lfloor s/2\rfloor$. For $h>0$ remove the current columns and strips from all passive targets. These tests are on ordinary types of the open coefficient, so they can be applied throughout the auxiliary comparisons. For each such type $w$ tensor by $(N-w_5,\ldots,N-w_1)$ and take determinant power $N$, combining the extra factor with the free trace strip by horizontal Pieri. An identical spectator type at fixed $h,m,s$ is tested once.

| $h$ | $m$ | $s$ | Support | Incoming | Middle | Outgoing | Left |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0 | 12 | 1341 | 57423 | 56081 | 1 |
| 0 | 1 | 1 | 75 | 0 | 182 | 182 | 0 |
| 0 | 1 | 2 | 6 | 0 | 0 | 0 | 0 |
| 0 | 1 | 3 | 4 | 0 | 0 | 0 | 0 |
| 0 | 3 | 0 | 12 | 43 | 10818 | 10775 | 0 |
| 0 | 3 | 1 | 19 | 0 | 0 | 0 | 0 |
| 0 | 5 | 0 | 11 | 0 | 27 | 27 | 0 |
| 1 | 1 | 0 | 60 | 91 | 17668 | 17577 | 0 |
| 1 | 1 | 1 | 26 | 0 | 46 | 46 | 0 |
| 1 | 3 | 0 | 59 | 1 | 1265 | 1264 | 0 |
| 1 | 3 | 1 | 1 | 0 | 0 | 0 | 0 |
| 2 | 1 | 0 | 130 | 0 | 894 | 894 | 0 |
| 2 | 1 | 1 | 2 | 0 | 2 | 2 | 0 |
| 2 | 3 | 0 | 24 | 0 | 18 | 18 | 0 |
| 3 | 1 | 0 | 26 | 0 | 27 | 27 | 0 |

### Rank bounds

Apply the [transferred operator](../twelve/rectangular.md#the-full-transferred-operator), grouped by the paired partition, $\ell$, spectator and multiset of costs with last-label counts. A move of length $d$ in a root string removes $d$ odd ends. Denote that component by $d_d$. A diagonal rescaling by odd-end count and an overall scalar therefore give the polynomial test
$$
                    d_1+T d_2+T^2d_3+\cdots
$$
of unchanged generic rank. With the fixed output row projection $J$ take a basis complementary to $\ker Jd_1$, and the kernel itself. Divide the projected kernel columns by $T$ and specialize at zero. Thus the rank of
$$
                 Jd_1\quad\text{together with}\quad
                 Jd_2\big|_{\ker Jd_1}
$$
is a lower bound for the full unprojected differential. This argument works over the field of rational functions in $T$ over the residue field. It does not require the projected maps to compose to zero. If this bound is insufficient the [move calculation](moves.py) uses every root string. The true operators in consecutive degrees compose to zero.

The [spatial highest vectors](band.py) reuse a single exterior-word calculation for identical lists of lengths, multiplicities and symmetries. Sorting different colour blocks has constant sign on a given list. The [colour action](action.py) reconstructs the raising equations on free pivot monomials by allowing all inverse replacements of one endpoint there. Highest dimensions before and after imposing the colour condition are checked against the independent characters. The [one-box computation](rows.cpp) uses 2039 output rows per target shuffle and is compared directly with the unoptimized calculation in groups of dimension at most four. The pivot and coefficient argument of the [earlier rank calculation](../twelve/rectangular.md#ranks) applies modulo $1009$. In particular the needed Pieri denominators and root-string factorials are units there.

For the signed 64-bit accumulators, a fixed spatial colour basis has at most six positive-cost marks, each with at most ten spatial choices. The two exterior head-$Z$ colours have at most ten choices each at fixed multiplicities. The remaining marks have length zero. Thus at most $10^8$ monomials contribute before a move. The bound $10^8\cdot5\cdot20\cdot10\cdot2\cdot1009$ covers all spatial components, marks and signed replacements. The colour contraction has fewer than $2^{30}$ terms of size below $1009^2$.

The [record](second.log) has 88,370 middle multiplicities. Its single possible class is detected by [the next cost equation](creation.md). This completes the second-family calculation.
