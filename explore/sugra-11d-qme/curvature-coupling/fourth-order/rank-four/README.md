# Fourth order on a four-plane and the scalar equation at all orders

The fourth residual is nonzero on two sets of conserving waves. The [eleven-input correction](eleventh.md) cancels it on five tangent vectors and seven ordinary form waves for **every** conserving momentum list in a four-plane. A [separating minor](separate.md) proves this directly. An [intersection formula](hodge/) gives the same correction and solves the scalar sewing equations at all orders. The [Ward lift](lift.md) supplies a five-dimensional symbol solving the equation for **all** polarizations on these momentum lists. The [rank-five remainder](kernel.md) vanishes on a [family with eight planar momenta](fullrank.md). On a spanning example both the differential and the sewn residual give $2374272/25$ in the displayed scaling. With [separate balance and arbitrary high tangent vectors](planar.md) six corrections span all six coefficients, preserving the four-plane solution and puncture projection. The same correction covers the [shifted family](imbalance.md). With [unrestricted shifts and tangent high vectors](tangent.md), the projection has dimension eleven and eleven boundaries suffice. Neither the restriction nor its lift assumes a solution of the unrestricted equation.

Use the [fourth-order equation](../README.md) at unit coupling, canonical sign $\sigma=1$, and the simultaneous derivative and Ward conditions of [STRONG.md](../STRONG.md). In the table multiply the actual $B$ and $R_4$ by $1024\cdot24^3\pi^{10}$ for display. The inputs are [two conserving lists of five vector and seven form waves](seven_plane.log), numbered by their seeds. All momenta lie in a four-plane.

| Input | Marked heat term | Scaled $\{J,B\}$ | $\{K,K\}/2$ | Scaled $R_4$ |
|---|---:|---:|---:|---:|
| 149 | $0$ | $16142704052/35$ | $-30855076072/25$ | $-296699052764/175$ |
| 190 | $0$ | $160618763968/35$ | $-29232041696/25$ | $-1007718111712/175$ |

These are strict integrated cochain values for **every** simultaneous third primitive. They prove a nonzero residual cochain. Testing its cohomology requires testing boundaries as well.

## A single equation in the full Ward complex

Let $C$ be any candidate in $S^{11}_{35}$, the strict integrated eleven-input space with all ten Ward equations and the positive derivative bounds. Denote the count-preserving and count-raising parts of $Q$ by $d_0,d_2$, and write subscripts for form count. Then $QC=R_4$ is equivalent to
$$
 d_0 C_5+d_2 C_3=(R_4)_5 .
$$
Here the Ward equations on the entire $C$ are essential. Indeed $QC-R_4\in S^{12}_{35}$. If its five-form part is zero, the [forward test](../../third-order/constant-forms/README.md#reduction-to-finite-dimensional-tests) gives zero at seven, nine and eleven forms. The numbers of active vector positions are $12-w+1=6,4,2$. At six positions the three matching systems use five vectors and three choices of a specified form out of seven, leaving four spectator form waves. The old full-column-rank minor still applies since those spectators may supply arbitrary momentum balance. The [reverse test](../../third-order/constant-forms/reverse.md#reverse-equations) gives zero at three and one forms using $w+1=4,2$ active positions. At four use three form waves and two choices of a specified vector out of nine. The joint test has two additional spectator vectors compared with the ten-input case. All identities hold on a dense open of conserving momenta, hence as polynomial symbols by the same balanced momentum injection. The [rank replay](ward_twelve.log) gives $73728$ pivots for the joint six-position test and the full four-row comparison for the reverse four-position test.

The right side needs precisely the following sectors at this count. The marked heat contact has eleven classical cubics and thirteen edges. For $J_j$ and $t$ classical cubic form vertices,
$$
 11+2t+j-13=5,
 \qquad (j,t)=(1,3),(3,2),(5,1).
$$
The mixed bracket needs $(J_1,B_5),(J_3,B_3),(J_5,B_1)$ and the half self-bracket needs $(K_1,K_5),(K_3,K_3)/2$. The five-form equation here concerns unrestricted momenta. On the four-plane it is identically zero by the index count below. The seven-form projection on that plane gives an independent necessary condition on a primitive.

## Restriction to a four-plane

Use the ordered covectors $e^0,\ldots,e^4$ and their dual vectors $(e_0),\ldots,(e_4)$. In these paragraphs $p_i$ is a covector in the span of the first four covectors. A tangent vector $u_i$ uses the dual first four directions and satisfies $p_i(u_i)=0$. Each ordinary form wave is $p_i\wedge e^4$. The evaluations needed in a sewing also allow one exceptional input.

Both two-loop contacts vanish on these momenta. The same argument applies at any positive loop order of the [full-wedge heat contacts](../README.md#orders-and-the-remaining-group). At positive heat times every current is a linear combination of the external momenta. Both holomorphic circuit rows in the fifth direction vanish. The scalar top form of [the contact representation](../subdivision.md) is thus zero, also with holomorphic derivatives at the marked vertex. Those derivatives multiply by momenta or current components. This argument applies before integration.

For a correction of odd arity $n\ge5$ and form count $w$, its principal weight is $5n-20$. Counting derivatives on potentials gives $(7n-20+w)/2$ momentum powers and $(n-4+w)/2$ volume determinants. Each determinant requires a fifth-direction covector. With only tangent vectors and ordinary forms, each potential supplies one, so $w=n-4$. A single normal vector or a single tangent potential instead requires $w=n-2$. Indeed the number of fifth-direction covectors minus fifth-direction vectors must be exactly the number of determinants, by diagonal scaling. This excludes the other counts without using a choice of tensor generators. For $R_4$ itself the determinant exponent is $(7+w)/2$, so on the ordinary inputs $w=7$. With arbitrary polarizations in that momentum plane, the number of available fifth-direction covectors is at most $w$, so $w\ge7$. At equality every vector is tangent and each potential uses its normal component. If a difference of genuine Ward cochains vanishes at seven forms here, the forward tests at four and two active positions still apply since that many momenta can be independent in the plane. This proves vanishing at nine and eleven forms too. It does not turn an arbitrary scalar into a Ward cochain.

### Ward equations on the restricted interaction

For each interaction write $L_n$ for the scalar multiplying the ordered determinant of four tangent polarizations in the first formula below. With the momenta kept in all $n$ slots, the three responses needed for sewing are
$$
 \begin{aligned}
 V(u_1,u_2,u_3,u_4;\text{ordinary forms})&=\det(u_1,u_2,u_3,u_4)L_n,\\
 V((e_4),u;\text{ordinary forms})&=p_i(u)L_n,\\
 V(u,v;\ p_i\wedge\ell,\text{ordinary forms})&=(p_i\wedge\ell)(u,v)L_n .
 \end{aligned}                                                    \tag{1}
$$
In the second line $i$ labels the normal vector and in the third it labels the exceptional form. The covector $\ell$ is tangent.

For the first formula use [the polarized Ward equation](../../third-order/constant-forms/ward.md#1-equations-on-the-seven-input-symbol) on five tangent vectors with constant form $e^4\wedge\ell$. The form-to-vector side is zero. The five remaining responses are the coefficients in a linear relation of five tangent polarizations, since $\ell$ is arbitrary. Generically that relation is unique and its coefficients are the signed four-by-four minors. Dividing out the minors gives the same value on every omission. This value is independent of each polarization, by using the omission of that slot. Every two four-element subsets are connected by single exchanges. Thus $L_n$ is symmetric in all momenta, independent of the positions of the vectors.

On one normal and two tangent vectors take the same constant form. Choosing $\ell=p_i$ at the normal position $i$ kills the term turning that vector into a form. The other two responses divided by $p_i(u)$ or $p_i(v)$ therefore agree. By varying the two positions and polarizations the ratio is a scalar $r_i$. Arbitrary $\ell$ now gives the third line with $r_i$ in place of $L_n$. For a tangent constant form $f$ use three tangent vectors at positions $I$. Since $p_i(u_i)=0$, the signed contribution of turning the $i$th vector into a form is $-r_i(p_i\wedge f)$ on this ordered triple. The form-to-vector side is $L_n$ times the sum of $p_j\wedge f$ for $j\notin I$, by contraction with the four-dimensional volume. Hence
$$
 \left(\sum_{\substack{i\in I\\\text{vector positions}}}(r_i-L_n)p_i\right)
       \wedge f
$$
vanishes on each such triple. For an independent triple of polarizations the parenthesized covector annihilates all three vectors, since $f$ is arbitrary. Vary them freely in their distinct hyperplanes. This forces that covector to vanish, and independence of the three momenta gives $r_i=L_n$.

The scalar is polynomial on the balanced momentum space. In fact its ratio formula is regular wherever four assigned transverse polarizations can have nonzero determinant. With nonzero momenta this is possible unless their four hyperplanes all coincide, by elementary independence of representatives. All excluded loci have codimension at least two. Regular functions there extend over the affine space. It has determinant character $n-3$ and degree $4(n-3)$. At $n\ge7$ each slot can first be assigned an ordinary form, leaving the four independent polarizations on other slots. Thus the scalar vanishes to order at least two in each momentum on the open where the others are nonzero, by the derivative bounds on $V$.

For completeness, simultaneous two-derivative representatives exist for this scalar. Before imposing the four total momenta take the exterior tensor product of the squared single-momentum ideals. Each has depth one by its finite-length quotient. The tensor product thus has depth $n$ at the origin. Outside that point a nonzero slot is free and one eliminates its momentum. Hence the four total momenta form a regular sequence there, and the quotient embeds into the ordinary balanced ring as the product of the remaining squared ideals. They are regular also at the origin by induction on the four equations. Any kernel at a successive step is supported at the origin by the same elimination, and the depth remaining is positive. After all four equations the depth is $n-4\ge2$. The sections with the indicated vanishing on the punctured balanced space therefore extend. Taking symmetric group and special-linear invariants is exact in these finite homogeneous degrees.

## Scalar equations and the recovered third primitive

For the output put the five vector waves first, using positions $0$ to $4$, and write
$$
 \epsilon_i=(-1)^i\det(u_0,\ldots,\widehat{u_i},\ldots,u_4) .
$$
A list of covectors $D_i$ contributes the value
$$
 -\sum_{\substack{0\le i\le4\\\text{vector positions}}}\epsilon_i D_i(u_i).
$$
For the differential of an interaction of arity $n$, at $n+1$ balanced momenta use
$$
 D_i=\sum_{\substack{j\ne i\\\text{external positions}}}
          p_j L_n(p_i+p_j,p_{\widehat i,\widehat j}).
                                                               \tag{2}
$$
Indeed the two-form fusion is zero since the two forms share $e^4$. A vector acting on an ordinary potential gives $p_j(u_i)e^4$ at the fused momentum. The vector bracket gives the same contributions with $i,j$ exchanged and the indicated alternating signs.

For a bracket of arities $l,m$ use $l+m-2$ external waves. For a subset $A$ of external positions let $k_A$ be their total momentum. The formula is
$$
 D_i=\sum_{\substack{A\ni i,\ |A|=l-1\\\text{external subsets}}}
 k_A L_l(p_A,-k_A)L_m(p_{A^c},k_A).                           \tag{3}
$$
To verify the signs put the potential derivative on the left first. With four external vectors on the left its current is their determinant times $(e_4)L_l$. Inserting this into the first vector position on the right yields $\epsilon_j k_A(u_j)L_lL_m$ for the one vector $j$ on the right. With two external vectors $i<j$ on the left the inserted tangent current is $(k_A(u_j)u_i-k_A(u_i)u_j)L_l$. Its determinant on the right with the subset sign $(-1)^{i+j-1}$ gives $-(\epsilon_i k_A(u_i)+\epsilon_j k_A(u_j))L_lL_m$. Reversing the potential derivative covers the cases of one and three external vectors on the left. In each case $\epsilon_i u_i$ summed over the five positions is zero by the determinant identity, so these are exactly (3). Zero and five external vectors on the left give zero. For a half self-bracket divide (3) by two. These are the [canonical signs](../../third-order/README.md#signs-and-dependence-on-the-second-order-primitive).

The full set of polarized tests at fixed generic momenta vanishes exactly when $D_i$ is one common covector modulo $p_i$ at every position. Sufficiency follows from transversality and the determinant relation. Conversely choose four allowed independent vectors at four positions and define the common covector there by matching their four evaluations. Varying a fifth vector identifies the restriction of this covector to its hyperplane. Now choose another basis from four of the other positions, available from arity eight. The same argument recovers the first four hyperplanes as well. In particular the corresponding polynomial conditions hold at all specializations where the first two momenta remain independent. The replay eliminates the common covector using those first two.

The dimension check uses the four-variable character $H$ of polynomial functions of a single momentum of degree at least two,
$$
 H(x)=\prod_{i=1}^4(1-x_i)^{-1}-1-\sum_{\substack{1\le i\le4\\\text{axes}}}x_i .
$$
Take the $n$th symmetric power by the Newton recurrence, multiply by $\prod_{i=1}^4(1-x_i)$ for the total momentum resolution, then extract determinant weight $n-3$ by Weyl alternation. The individual variable cutoff $n$ suffices since alternation shifts each exponent by at most three. The exact [dimension replay](rank_four.log) gives
$$
 \begin{array}{c|r|r|r}
 n & \text{all balanced scalars}&\text{two derivatives before balance}&\text{two derivatives after balance}\\ \hline
 7&4&2&1\\
 9&79&33&10\\
 11&4136&1256&223
 \end{array}
$$
The first column uses the Schur character of the rectangular partition with four parts $n-3$ on the standard representation of the permutation group, averaged over cycle types. It provides a separate count without derivative bounds.

For $J$ the [flat vertex](../../flat_vertex.py) gives $L_5=\det(p_0,p_1,p_2,p_3)^2$. For $K$ the one-dimensional result and $QK=-\{J,J\}/2$ give
$$
 L_7=\frac1{10}
 \sum_{\substack{i;\ A\sqcup B=\{0,\ldots,6\}\setminus\{i\}\\
                  \text{unordered triples }A,B}}
 \det(p_i,p_A)^2\det(p_i,p_B)^2 .
$$
Indeed the scalar on the right without its factor is nonzero, has the required symmetry and powers and its image by (2) is minus five times (3) for $J,J$. For determining the factor a single nonzero evaluation suffices since the actual solution exists. The replay uses three independent profiles.

For $1024\cdot24^3\pi^{10}B$, the heat term drops and (2) must equal (3) for $J,K$ modulo the common covector and momentum lines. A basis is given in [ninth.json](ninth.json). Each row specifies six four-by-four momentum determinants by bit masks on positions zero through eight. Take rows of each determinant in increasing position order and sum the product over all $9!$ simultaneous permutations, with no factorial divisor. The coefficient vector in that basis is
$$
 \left(-\frac2{945},\frac{173}{20160},-\frac1{1120},-\frac{179}{6720},
 -\frac{29}{30},-\frac{13}{84},\frac{153}{280},\frac{781}{1260},
 -\frac{31}{105},-\frac{44}{105}\right).
$$
The fourteen inputs for the basis rank and both independent ten-momentum rational solves are recorded by their generation in [rank_four.py](rank_four.py). Each solve has coefficient rank ten and the same augmented rank. The [existence of a simultaneous primitive](../STRONG.md#application-to-the-primitive) and the scalar dimension bound therefore identify this restriction on every input. No inference from sample equality alone is needed.

Finally use (3) twice on the two [recorded waves](seven_plane.log). For the separate [direct sewing check](seven_plane.py) use the [published integer columns](../../third-order/constant-forms/ward.json). The potential derivative has three forms with $105$ assignments or five forms with $350$ assignments. The other counts vanish by the fifth-direction test. Both calculations agree exactly on the half self-bracket.

## Replay

Use Python 3.10 or newer, NumPy, python-flint and Clang with C++17 support. Run `./replay.sh` here for all checks. The longest is the [separating test](separate.py). The first three commands below reproduce the two residual values and the Ward ranks.

```sh
python3 -IB ward_twelve.py | cmp - ward_twelve.log
python3 -IB seven_plane.py | cmp - seven_plane.log
python3 -IB rank_four.py | cmp - rank_four.log
```

The determinant sum in [ninth.cpp](ninth.cpp) bounds each input minor by $10^5$, keeps each triple product below $10^{15}$ and accumulates the sum of six-factor products below $9!\,10^{30}$ in signed 128-bit integers. The independent seven-input evaluation uses checked integer conversion and signed-overflow trapping. The full four-plane boundary equation for an eleven-input scalar is (2) equal to minus (3) for $J,B$ plus half (3) for $K,K$, with the displayed scaling. The [solution](separate.md) compares all 72 wedged coordinates on each of 160 configurations.

## Independent checks

The [second dimension calculation](review/dims.py) uses the identity
$$
 \mathrm{Sym}_t H=\mathrm{Sym}_t(H+1+V)\,(1-t)
 \sum_{\substack{0\le j\le4\\\text{exterior powers}}}
 (-t)^j\wedge^j V ,
$$
where $V$ is the four-dimensional linear momentum representation and $\mathrm{Sym}_t$ generates the symmetric powers. In extracting a determinant character of exponent $m$, the complementary Schur partition for $\wedge^j V$ is $(m^{4-j},(m-1)^j)$. The [cycle averages](review/dims.log) give the same nine dimensions. The [direct polarized replay](review/waves.py) takes Lie derivatives of individual waves and contracts the potential current against the opposite vector derivative. It avoids elimination of a common covector. Eighteen tests recover the ten coefficients and [both residuals](review/exact.log). The [integer orbit calculation](review/exact.cpp) groups equal signed monomials before evaluating and traps signed overflow.

The scalar calculation, separating test and Ward lift are by the independent AI reviewer `tensor_transfer`. The second calculation and the intersection solution are by `m5_sign_audit`, with an independent geometric derivation and genus-two test by `bulk_four`.
