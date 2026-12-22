# Nineteen gauge slots and one vector at order eight

Evaluation of the [order-seven model](../support/README.md) is an isomorphism on every ordinary colour type supporting [one-vector transport cohomology](../shear8.md) at determinant order eight and gauge length nineteen. The same holds after adjoining the [four further eighteen-letter types](../tetra18/README.md). Consequently the kernel and cokernel of this colour map each have zero one-vector transport cohomology at this weight. Indeed permutation splitting on the ordinary letters commutes with jet substitution, integration and transport. This statement concerns the transport differential alone.

The [character test](dimension.py) finds 41,217 copies on 31 types. Eighteen types are covered by the order-seven scalar comparison. The thirteen additional types contain 38,003 copies. They have first row at least twelve, excluding descendants of the seventeen-letter relation and all contributions from the generators of shapes $(5,5,5)$ and $(8,4,4)$, by the [first-row bound](../support/README.md#source-and-target). The four additional eighteen-letter generators have no descendants here by the first-bracket characters. The [action bounds](../action/README.md) apply to the other Schur factors.

At $(14,2,2,1)$ and $(14,2,1,1,1)$ use [direct columns](direct.txt) with the [active matrix blocks](../support20/README.md#evaluation-and-replay). There are $1144+18=1162$ and $978+20=998$ pivots respectively. The first number counts ordinary trace products and the second counts marked pairs. The [marked-trace argument](../old18/README.md#direct-test-at-1441) applies since all binary eighteen-letter terms are available and their extra types do not contribute.

## The first bracket

Use the [initial slot count](../old18/README.md#first-restrictions). At nineteen letters the terms with eighteen initial slots have one bracket, including the bracket on the $(15,3)$ generator. The [multiplicity calculation](bounds.py) gives the first numeric column below. For the eleven remaining shapes write their row lengths in base 36. In the next columns $K$ is the formal skew-trace kernel for sixteen-dimensional rotations and $P$ the independent-row kernel for the two octics. The odd column counts the remaining seventeen-letter generators of $K$ with two bracket substitutions. The last column is the rank required on $K$ at total cyclic degree eighteen.

| Shape | First | $K$ | $P$ | Odd | Degree eighteen |
|---|---:|---:|---:|---:|---:|
| e32 | 8 | 8 | 6 | 0 | 2 |
| e311 | 28 | 11 | 7 | 0 | 4 |
| d3111 | 11 | 4 | 4 | 0 | 0 |
| d222 | 0 | 2 | 2 | 0 | 0 |
| d2211 | 12 | 10 | 7 | 1 | 2 |
| d21111 | 2 | 3 | 3 | 0 | 0 |
| d111111 | 0 | 2 | 2 | 0 | 0 |
| c31111 | 1 | 4 | 3 | 1 | 0 |
| c22111 | 7 | 4 | 2 | 1 | 1 |
| c211111 | 0 | 1 | 1 | 0 | 0 |
| c1111111 | 0 | 0 | 0 | 0 | 0 |

Take a Cartan element $X_i$ perpendicular to $H=e_7-e_8$ and an element $Z_i$ of the root $\mathfrak{sl}_2$ of $H$ for each label $i$. Extract the coefficient of $t^3$ on $X_i+tZ_i$. Each $X_i$ commutes with every input. A bracket therefore uses only root entries. In a term with one bracket $[Z_i,Z_j]$ the third root entry $Z_k$ must lie in the same invariant factor. Invariance on the root algebra gives, up to a common nonzero constant,
$$
 \det(Z_i,Z_j,Z_k)\,T(H,H,X_{\rm rest}).
$$
Indeed with all other entries fixed the restriction to the two slots is an invariant bilinear form, determined by its value on $H,H$. Terms with more brackets vanish by the [root-triple argument](../old18/README.md#first-restrictions).

The [test](first.py) uses [columns](first.txt) with the shape, family, bracket location and permutation of positions numbered from zero down consecutive Young columns. Alternate each column in its row labels. Use the first two permuted positions in the bracket. Families $0,8,12,14$ take no high factor or a symmetric adjoint trace. Family $88$ takes two octics. Families $77,711$ pair the marked slots of symmetric traces of degrees $8,8$ or $8,12$, leaving rows of seven and seven or seven and eleven entries. These unprojected tensors are available by the [fourteen-letter](../../../../type-i/exceptional/pair104.md) and [binary eighteen-letter](../pairs18/README.md) comparisons. Location $0$ or $1$ places the bracket in the first or second row. Fill the rows in order, then the remaining metrics. At location $2$ fill both rows first, then use the bracket in the next metric. Sum over the possible third root position with its displayed determinant. The doubled roots and pair weights give the Cartan entries as in the earlier restriction. All 69 first columns are independent. A relation therefore has zero part with eighteen initial slots.

## Removing the orthogonal relations

Let $L$ be the free Lie algebra and write $C_r=(\operatorname{Sym}^r L)_L$ and $M_\lambda=(S_\lambda L)_L$. Follow the [orthogonal reduction](../old18/README.md#removing-the-orthogonal-kernel) after lifting the two octics to $D=(\operatorname{Sym}^2(\operatorname{Sym}^8 L))_L$. The resulting formal trace relation belongs to $K$ and has total cyclic degree at most sixteen. By the [comparison complex](../kernel/README.md#the-comparison-complex), $P$ and the odd descendants in the table embed as a direct sum in $K$. Only the shape $(11,3,3)$ contributes among the odd generators. The [spin tests](spin.cpp) marked **top** in the [records](spin.txt) have total cyclic degree eighteen. They annihilate both summands and every product of degree at most sixteen. The [signed matching calculation and active-cycle test](../old18/README.md#the-spin-tests) give the last-column ranks, so the relation lies in those two summands.

Remove $P$ by changing the lift. The odd descendants have neither signature $(8,8)$ nor $(10,6)$ since before substitution a single bracket in two symmetric powers has third row at most one. All other degree-sixteen products carry a metric. The [cyclic tests](cyclic.cpp) on these two signatures give 94 independent copies on the eleven types, the full multiplicity of $D$. Hence the adjusted lift vanishes.

To eliminate the remaining odd descendants, take signature $(8,4,4)$. It occurs in no remaining source term. At seventeen letters the projection of the $(11,3,3)$ relation has a nonzero component with the sole bracket in the eight-block by the [spin-one calculation](../seventeen/octics.md#the-four-remaining-shapes). There can also be a bracket in one of the two interchangeable four-blocks. We test these two possibilities independently.

On three label coordinates the one-bracket hook of $C_r$ is $\det\otimes\operatorname{Sym}^{r-2}$. Use the alternating triple on the active positions. Denote the remaining three symmetric lengths by $p_i$, so they are $8,4,4$ with two subtracted from the bracket block. Removing the determinant from $(11,3,3)$ leaves $(10,2,2)$. This occurs once in the three symmetric powers. Indeed its multiplicity is the weight $(p_1,p_2,p_3)$ in $\det^2\otimes\operatorname{Sym}^8$ by the Cauchy formula. A highest polynomial on the three block variables $Y_i$ is
$$
   \det(Y_1,Y_2,Y_3)^2
       \prod_{i=1}^3 (Y_i^1)^{p_i-2}.
$$
Contract this polynomial with the passive entries, multiplying coefficients by the factorials of the coordinate counts. The omitted row factorials depend only on the choice of hook.

Use the [transpose of bracket substitution](../old18/README.md#the-spin-tests) twice. In a block of cyclic degree $r$ and excess $f>0$, retain $f+2$ ordered active positions with all insertions of the other $r-2$ entries. Each merge replaces adjacent active positions by a skew label. A triple reduced to two positions supplies the same factor two for either orientation. At the end exactly one triple remains. Thus for a fixed test column the number of completed active blocks is independent of where the triple remains. Fully passive blocks also give a common multiplier. Assign coordinates to the original and merged labels as in the program. Each assignment is allowed on the iterated exterior pairs. This gives linear tests on the two possible hook coefficients with a common scale per test and a fixed scale per coefficient.

The **odd** records give the following pairs of rows modulo $1009$, with columns for the eight-hook and four-hook respectively.
$$
 \begin{array}{c|cc}
 d2211 &(0,920)&(463,463)\\
 c22111&(462,308)&(427,0)\\
 c31111&(268,662)&(197,0)
 \end{array}
$$
Each pair is independent. Thus every nonzero initial combination has a nonzero descendant projection on the indicated type. Each descendant has multiplicity one there. This kills the remaining kernel component.

## The lower projection of the octic gradient pairing

The formal relation now vanishes. Use the [descending cyclic projections](../h1/README.md#the-formal-cyclic-projections) for the remaining products. With an external metric, all required internal shapes of $M_{(10,4)}$ and $M_{(6,6)}$ separate already on $(10,4)$ and $(6,6)$ respectively. Without metrics, the latter still separates on the two sixes. For four nineteen-letter types, supplement the $(10,4)$ projection of $M_{(10,4)}$ with the component of cyclic degrees $(10,2)$, two below its starting degree.

First remove the single degree-fourteen trace. Also remove the single degree-twelve trace before the supplementary test. Indeed $M_{(10,4)}$ has no such component, since $C_{12}$ on fourteen letters has no $(10,4)$. Products retaining an external metric cannot contribute a single trace. In signature $(10,2)$ a product with an external metric would require its other factor to have a single ten-block. The only remaining candidate of sufficient degree is $M_{(6,6)}$ and $C_{10}$ at twelve letters contains no $(6,6)$. These multiplicities are checked in [bounds.py](bounds.py).

Use the [octic gradient pairing](../../../../type-i/exceptional/pair104.md) on skew matrices $X,Y$ with the vector trace form. Write $\operatorname{tr}$ for vector trace. Its reflection-even terms of raw trace lengths twelve and two are
$$
\begin{aligned}
 &8(-180)\,6(84)\big[
 \operatorname{tr}(X^7Y^5)\operatorname{tr}(Y^2)
 +\operatorname{tr}(X^5Y^7)\operatorname{tr}(X^2)\big]\\
 &\qquad -\frac{20160^2}{2\cdot6\cdot4}
      \operatorname{tr}((XY)^6)\operatorname{tr}(XY).
\end{aligned}
$$
The first line differentiates the eighth trace and the product of sixth and second traces. For the second, the Pfaffian pair on invertible inputs is
$$
 \frac{20160^2}{4}\operatorname{Pf}(X)\operatorname{Pf}(Y)
                           \operatorname{tr}((XY)^{-1}).
$$
Set $\prod_i(1+z t_i)=\det(1+zXY)^{1/2}$ with constant coefficient one. This is a polynomial of degree eight by the Pfaffian of $X^{-1}+zY$. Its top coefficient is $\operatorname{Pf}(X)\operatorname{Pf}(Y)$. Thus the pair equals $20160^2 e_7(t)/2$, with $e_7$ the elementary symmetric polynomial and $\sum_i t_i^j=\operatorname{tr}((XY)^j)/2$. The partition $(6,1)$ has coefficient $-1/6$ in power sums. Polynomial continuation removes invertibility. The identities hold in formal traces through fourteen letters by the [disjoint rotation test](../../../../type-i/exceptional/three.md#injectivity).

In the longer trace put $X=1+uA,\ Y=uB$ and read the coefficient of $u^4$ by a cyclic functional taking values $1,-2$ on the rotation classes of $AABB,ABAB$ and zero otherwise. This kills cyclic degree twelve by $4-2\cdot2=0$. It kills degrees at most eight since each of the eight scalar entries must be a singleton Lie word and there must also be an active word. Signed reversal restricts to even cyclic degrees. In the shorter trace read $Y^2$. This is therefore a test of $C_{10}C_2$.

Before applying the test substitute $X\mapsto aX+bY,\ Y\mapsto cX+dY$ in both traces. For two chosen $Y$ positions in the longer trace with $\ell$ entries strictly between them, the value is
$$
                     \binom{10}{2}-3\ell(10-\ell).
$$
Indeed the two $A$ positions alternate with the $B$ positions in $\ell(10-\ell)$ choices. If $i$ of the four chosen $Y$ positions in both traces were originally $X$ positions, this multiplies $a^{7-i}b^ic^{3+i}d^{4-i}$. Project by $(\partial_a\partial_d-\partial_b\partial_c)^4$ at $a=c=1,\ b=d=0$. The three test values in order are $11088000,11088000,3801600$. Hence the component on $(10,4)$ is nonzero,
$$
             8(-180)\,6(84)\,2(11088000)
           -\frac{20160^2}{48}3801600=-48283361280000.
$$

The type $(10,4)$ occurs once in $C_{10}C_2$ at fourteen letters. Up to scale, select two slots in each symmetric row, pair them by either bijection, bracket each selected first-row entry with its partner and place the two results with the eight untouched first-row entries in the ten-block. The two remaining second-row entries form the two-block. Sum over choices. This equivariant map is nonzero by the rank tests themselves, so it realizes the required projection. Substitution preserves the cyclic degrees.

For fixed partners $U,V$ in the second row, differentiate the simultaneous conjugation identity of the symmetric ten-trace twice. The sum over distinct first-row slots with brackets $[X_i,U],[X_j,V]$ equals minus the sum with $[[X_i,U],V]$ in a single slot. Cyclicity puts this slot last, leaving the symmetrized nine-fold product up to a common factor ten. Interchanging $U,V$ gives the same sum since the difference is the adjoint action of $[U,V]$.

| Shape | Rank on $(10,4)$ | Joint rank |
|---|---:|---:|
| d3111 | 41 | 42 |
| d222 | 17 | 18 |
| c31111 | 61 | 63 |
| c211111 | 23 | 24 |

After this step the remaining lower projections are the ordinary single traces and the two sixes with their independent metric products. This proves injectivity and completes the comparison.

## Replay

Run `bash replay.sh | cmp - replay.log` with Python 3, NumPy and C++17. The [columns](columns.txt) use the [cyclic format](../cyclic19/README.md#columns-and-functionals), with 1002 denoting the lower projection in the [receipt](replay.log). There are 57 slot and shape cases with 487 required cyclic pivots. The ordinary labels take four bits each, with at most eight per word. All modular pivots give lower bounds over the rationals.
