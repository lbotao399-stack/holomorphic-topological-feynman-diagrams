# The first possible odd auxiliary term

For the [power-seven coefficient](../filtered.md#the-first-possible-odd-auxiliary-contribution) take the ordinary algebra $E=E(5|10)$ with unit coupling and linear fields $\mathfrak h=\mathfrak{sl}_5$. Let $S$ be the [positive integrated complex](../../curvature-coupling/fourth-order/STRONG.md) with vector Taylor orders at least two, closed two-form Taylor orders at least one and all ten Ward equations. Then
$$
 H^d(E,\mathfrak h)_{20}=H^d(E)_{20}=0\quad(d\le12),\qquad
 H^{15}(E)_{20}\cong H^{15}(E,\mathfrak h)_{20}\cong H^{10}(S)_{30}.
$$
The last group is the middle cohomology of
$$
 3815 \xrightarrow{\ Q\ }20880\xrightarrow{\ Q\ }69374 .
$$
The entries are dimensions. The linear fields contribute no further terms or transgressions. Every ten-input representative can be taken to be the product of the ten constant-form operators applied to a seed of weight twenty. The [inhomogeneous two-form-count calculation](sextic/restriction.md) and [remaining primitives](sextic/) give
$$
                  H^{15}(E)_{20}=H^{15}(E,\mathfrak h)_{20}
                           =H^{10}(S)_{30}=0 .
$$
Thus both ranks together give $20880$.

## Seventh order and the two ends

The [retained equations](retained.md) identify the first three form counts of the seventh-order residual, modulo one simultaneous primitive, with the corresponding counts of the self-bracket of one closed auxiliary term. The [heat transfer on the interval](slab/transfer.md) sends the omission of its pure-vector part $t^7 A_0$ to the [ten-vector defect](slab/order.md) $-2t^6 A_0$. This keeps all graphs at the indicated order, including both boundary errors.

For the comparison use the [orthogonal cubic and quintic](type-i/initial.md), the [positive-vector representatives](type-i/positivity.md) and the [order-two adjustment](type-i/comparison.md). The last adjustment and the first two orthogonal orders are due to `mt_five_review`. At order three the source terms agree at zero and two external gauge fields for arbitrary harmonic two-form slots. The [high comparison](type-i/high/), the [two-gauge terms modulo currents](type-i/noncurrent/) and [transport of one marked current](type-i/current/) give a joint primitive in the two-gauge quotient. This makes $A_0$ a vector boundary and [solves the one-field-strength equation](retained.md#the-first-physical-equation). The three-field-strength residual reduces to the self-bracket of $A_2-d_2Z$. The [relative bracket and the closed pure-vector change](slab/relative/#simultaneous-primitive) give one primitive removing both coefficients, hence the three- and five-field-strength equations hold as well. For the next coefficient see the [fourth interval order](slab/four.md) and [detection on free currents](slab/current.md).

The [extension at determinant ten](through-seven.md) retains seven field strengths in the same equation. After this change the only contribution through this count is the self-bracket of its changed four-form-count component. The induced fifth component includes the bracket of the original six-form-count term with the pure generator. The [four-field-strength primitive](quartic/) eliminates this last square by a second flow, leaving the common solution unchanged through five. The [six-field-strength primitive and extension](sextic/#the-physical-interaction) remove the whole coefficient at power seven by a third flow. Its change at power fourteen begins at eleven field strengths.

The [determinant-eleven calculation](through-nine.md) gives the actual even coefficient at nine field strengths, with the lower interactions fixed up to the indicated closed changes and all three induced terms at power fourteen.

The [determinant-twelve calculation](through-eleven.md) gives the same solution through eleven field strengths. Both projected classes vanish with the first variation of the nine-current primitive included. The two new bulk corrections have four and six vectors. At power fourteen the last generator contributes $\tfrac12\{A''_6,Z_6\}$ in the units of the [flow calculation](through-eleven.md#the-odd-interaction-at-power-fourteen).

The [test at determinant thirteen](through-thirteen.md) accounts for both lower replacements at power twelve and the three generator changes at power fourteen. With the solution through nine fixed, the remaining class at thirteen field strengths is taken modulo the quadratic substitution on the closed eleven-field corrections. The [wall equation](../wall/thirteen.md) includes all four lower insertions through six vectors.

## The even character

Filter relative cochains by the number $m$ of positive letters. At fixed $m$, use the [support sequence](../../curvature-coupling/fourth-order/endpoint.md#fixed-positive-length) and shift the degree by $-(m+5)$. The ordinary polynomial term is supported in nonnegative degrees. Indeed the momentum argument in [the two filtrations](../../curvature-coupling/fourth-order/STRONG.md#the-two-filtrations) applies at weight twenty. For $m\ge5$ depth gives the top translation row. With at most four positive letters any lower row would have positive principal weight at most eight. The supported term has only nonpositive degrees since the all-negative Laurent row has degree $s-5-b$ at translation count $s$ and total pole $10+b$.

At shifted degree $-1-b$ on the puncture let $n,r$ be the length and weight of the positive planar Hamiltonians. Let $u,c$ count shear and normal traceless letters, $2-j$ be the remaining translation count and $6-a$ be the shear cohomology degree. The [orbit calculation](../../curvature-coupling/fourth-order/STRONG.md#localization-below-the-diagonal) gives
$$
 m=n+u+c,\qquad r=4+b+c-2j,\qquad a=u+3c-12-3j+3b .
$$
Equivalently the last two equations are
$$
 m+2r+u+c-(2-j)+6-a=m+4-b+20,\qquad
 3(r-2+j)+u+6-a=24 .
$$
For $m\le11$ and $b\ge-2$ the possibilities $n=r=0$ and $n=r=j=1$ violate $0\le a\le6$. Only $j=0$ remains by planar momentum depth, so $b\le6$. The [trace calculation](../../curvature-coupling/third-order/uniqueness/weight25/#stabilizer-cohomology-by-trace-removal) gives the following dimensions $h_{m,b}$ on the sheaf cohomology page. At $b=-1,-2$ all contributions have $u=0,a=6,r=10$. Thus no higher differential enters or leaves shifted degree zero, since its shear degree is zero and any outgoing target also has shear degree zero.

For ordinary degree $d\le16$ an off-diagonal term would have $b\le-2$, $m\le10$. At $b=-2$ the preceding calculation leaves $c=8$ and $n\le2$, with zero planar invariants at $r=10$. For $b\le-3$ put $\ell=-b$ and $D=d-8-2\ell-n-j$. Then $a=3D-2u$ and $r=8+D-u-j$. Thus $0\le D\le2-n-j$ and $r\ge8-D/2-j>1$. The planar depth test again forces $n\ge2$, $j=0$, so $n=2$, $D=u=0$ and $r=8$. The balanced two-slot representation embeds in $\operatorname{Sym}^{12}P^*$ for the planar doublet $P$, and the normal factor is planar trivial. This excludes all off-diagonal terms through degree sixteen without using an odd-weight condition. As in the relative comparison, the differential on the diagonal is the full integrated $Q$. Later differentials out of it would have negative shifted degree, and all possible earlier sources in the indicated range have vanished.

Let $\chi_m$ be the Euler characteristic of the supported term with positive sign at shifted degree zero. The [ordered product and support sequence](../../curvature-coupling/fourth-order/endpoint.md#computing-the-missing-dimensions) give
$$
 \dim S^m_{30}=\chi_m-\sum_{\substack{0\le b\le6\\\mathrm{punctured\ degrees}}}(-1)^b h_{m,b}+h_{m,-1}.
$$
All differentials internal to the negative shifted degrees cancel from this sum. The [character calculation](dimensions.py) uses the same Laurent characters with root grid seventeen, valid since $4+3\cdot20/5=16<17$.

| $m$ | $\chi_m$ | $h_{m,0},\ldots,h_{m,6}$ | $h_{m,-1}$ | $\dim S^m_{30}$ |
|---:|---:|---|---:|---:|
| 0 through 2 | 0 | 0,0,0,0,0,0,0 | 0 | 0 |
| 3 | 0 | 0,0,0,0,1,1,0 | 0 | 0 |
| 4 | $-2$ | 0,0,0,0,2,5,1 | 0 | 0 |
| 5 | $-2$ | 0,0,0,0,3,9,4 | 0 | 0 |
| 6 | 0 | 0,0,0,1,6,7,2 | 0 | 0 |
| 7 | 15 | 0,0,0,6,8,2,0 | 0 | 15 |
| 8 | 367 | 0,0,3,10,3,0,0 | 0 | 371 |
| 9 | 3818 | 0,2,9,4,0,0,0 | 0 | 3815 |
| 10 | 20879 | 2,9,6,0,0,0,0 | 0 | 20880 |
| 11 | 69373 | 9,10,1,0,0,0,0 | 1 | 69374 |

## A seven-input differential

Use the [volume and polarization convention](../../curvature-coupling/fourth-order/SEVEN.md) on seven waves with momenta $p_i$, indexed from zero. Vector polarizations are $u_i$ and potential polarizations are $\alpha_i$, representing $p_i\wedge\alpha_i$. For a bit mask $A$ let $p_A$ list the covectors in increasing order of its set bits. A row $A,B,K,f_0,\ldots,f_4$ in the first half of [the certificate](seven.in) denotes the seed
$$
 \det(p_A)\det(p_B)\det(p_5,\alpha_5,p_6,\alpha_6,p_K)
 \prod_{\substack{0\le i\le4\\\mathrm{vector\ slots}}}p_{f_i}(u_i).
$$
Alternate in the five vectors and symmetrize in the two forms without factorial division. Each momentum appears at least twice. The principal weight is $2\cdot18-2\cdot7-2=20$. Apply the ordered product of the ten constant-form actions. Its output lies in $S^7_{30}$.

Test its differential on eight vectors. The second half of the certificate gives the eight conserved momenta followed by the eight coordinate polarization labels, all transverse. For each pair $i<j$ put the sum of their momenta first with vector
$$
 (-1)^{i+j-1}\big(p_i(u_j)u_i-p_j(u_i)u_j\big)
$$
and keep the other six waves in order. Apply the ten actions to this test in lexicographic order. The operator for a coordinate two-form $f$ sends $u$ to $-\iota_u f$ and $\alpha$ to $(f\wedge p\wedge\alpha)^\sharp$, with the sign of all preceding vector slots. Here $\sharp$ uses the inverse volume. The [replay](seven.cpp) expands in coordinate directions, discarding only states unable to reach two forms. It stores the coefficient of the last covector in the paired determinant at the base-seven address of the five momentum labels paired with the vectors. The final permutation sum supplies both five-momentum determinants and the last covector. All determinant entries have size at most twenty, so $5!\,20^5<2^{31}$. In one action at most $7\cdot25$ terms of magnitude bounded by $256\cdot20$ reach a direction word. Pairings and elimination reduce after each multiplication or dot product.

The determinant of the fifteen columns on the fifteen tests is $99$ modulo $251$ and $219$ modulo $257$. Reversing the ten actions gives $152$ modulo $251$, as required by the odd sign of their reversal. Hence the full seven-slot differential is injective over characteristic zero. Together with the zeros in the table this proves relative vanishing through degree twelve.

Finally the linear-field spectral sequence uses scalar $\mathfrak{sl}_5$ cohomology exterior in degrees $3,5,7,9$. In total degrees fourteen and fifteen there are only entries of scalar degree zero. This excludes any incoming higher differential to relative degree fifteen or outgoing one from it, proving the absolute comparison.

```sh
python3 -IB dimensions.py | cmp - dimensions.log
out="$(mktemp -d)"
trap 'rm -rf "$out"' EXIT
c++ -std=c++17 -O3 seven.cpp -o "$out/ward"
for arg in '' reverse 257; do "$out/ward" $arg < seven.in; done | cmp - seven.log
```

## Support after the rank-three calculation

With $f=F_0$, $A=F_1$ let $Z_2$ be the [common-factor pencils of transverse rank at most two](../../curvature-coupling/fourth-order/pencils/#the-filtration). Then
$$
 H^{15}_{f=0,\,A\in Z_2}(E,\mathfrak h)_{20}
      \twoheadrightarrow H^{15}(E,\mathfrak h)_{20}
      \xrightarrow{\ \cong\ } H^{15}(E)_{20}.
$$
Indeed [the two normal extension tests](support.md) give the relative lift at zero constant form and remove the invertible three-space piece. The [regular calculation](regular.md) excludes the one possible Hessian coefficient from that lift. Hence the relative class comes from support on the common-factor locus of transverse rank at most three. The two components outside this support are disjoint on the integrable locus, and the nonintegrable locus is acyclic. On the difference of the two nested supports the relative group vanishes by the [Laurent calculation](rank-three.md), including both map ranks. Exactness gives the displayed surjection. This controls the possible odd coefficient in the [seventh-order self-bracket](../filtered.md#the-first-possible-odd-auxiliary-contribution). It does not establish that its self-bracket or the physical residual vanishes.

On the [mixed orbit](mixed/) the relative supported calculation, including the nonlinear change of the cubic and higher jets, gives the bound
$$
                79079-40376-38689=14
$$
in exterior count four. The other counts vanish. The connecting maps to the smaller support are separate from the [ordinary calculation](sextic/restriction.md).

If a relative lift is supported at $F_0=F_1=0$, its [two regular quadratic restrictions](zero-regular.md) vanish. For the pencil the last possible determinant coefficient $c$ satisfies $324c=0$ at a double eigenvalue. For the common factor the [exceptional vector calculation](zero-transverse.md) extends the vanishing to every smooth transverse cubic. The incoming coefficient is $3/4$. These calculations by `mt_scale_review` leave singular transverse cubics open.


On the support of map rank one the [smooth cubic calculation](one-cubic.md) leaves a single profile before the incoming map of coefficient $15/11$. It is therefore exact. The [eight-point calculation](one-points.md) admits nodal ternary cubics. Both restrictions vanish separately. Neither computation supplies a primitive on their union. These calculations are due to `mt_scale_review`.

The [triangle slice](triangle.md) and [higher variations](triangle-nonlinear.md) give zero in the formal completion at the triangle. On the nonzero-quartic affine chart the [degree-fourteen correction](one-quartic.md) descends this result, including all singular cubics on that chart. On the union with the smooth chart the [Hesse pencil computation](one-overlap.md) gives at least $2248-479-253=1516$ directions in degree fifteen from the degree-fourteen overlap. The [translation and shear equations](one-image.md) and the [positive vector equation](one-traces.md) bound the image from the larger open of cubics with three independent derivatives. In this projection the [two-prime calculation](one-penta.md) removes all $353-168=185$ fourth-degree candidates, leaving at most $21+21+4=46$ dimensions. Coupling to the [first linear excess](one-first.md) removes the middle row, giving $21+4=25$. The [mixed derivative](one-leading.md) removes the first $21$ by a rank of $224=185+18+21$. The [last four](one-last.md) cannot lift to the next length, since the joint ranks are $7=5+1+1$ and $101=98+3$. This makes the restriction to the first three lengths zero. The [fifth-degree equation](one-fifth.md) removes the next length. At the fifth length the [quartic pair](one-double.md) gives ranks $486$ and $9$. The [single-input equations](one-single.md) use the derivative of the full moving lift, eliminating the remaining radial term. Thus the projection to $\sigma\le3$ vanishes. The [remaining pairs](one-pair.md) and [all longer lengths](one-many.md) give zero in the entire minimal exterior quotient. The [higher exterior counts](one-restriction.md) give zero on the union of the two opens. Consequently the restriction map from the independent-derivative open to this union vanishes in degree fifteen. These calculations by `mt_scale_review` leave the nullcone open. The ordinary class of the physical input vanishes by the separate [transport calculation](sextic/).

On the essential-cubic open the [cuspidal calculation](one-cusp.md) reduces this support to the [conic with its tangent line](one-tangent.md). In the [normal calculation](one-depth.md) allow poles in the three normal variables and keep all six mixed coefficients regular. At degree fifteen and principal weight twenty, the projection through signed length four [vanishes](one-fourth.md). The [marked potential](one-marker.md), [positive-field matrices](one-block.md) and [two curve tests](one-quintic.md) extend this to [length six](one-sixth.md). The [three-slot reduction](one-three.md), [repeated degrees](one-repeat.md) and [two quintics](one-more.md) leave three profiles at length seven. The [five-slot test](one-five-slots.md) removes $11222$ and the [two-sextic calculation](one-sextic.md) removes $1233$. For $11123$ the [angular current](one-current.md) uses the incoming profile $1223$ and the two mixed factors in the local cohomology comparison. Thus the projection through length seven is zero. The [remaining list](one-more.log) has at most $10+9+5+2+1=27$ leading profiles in lengths eight through twelve. These results by `mt_scale_review` concern representatives on this support. The ordinary image is zero by [vanishing at degree fifteen](sextic/restriction.md), independently of the support calculation on nonessential cubics.
