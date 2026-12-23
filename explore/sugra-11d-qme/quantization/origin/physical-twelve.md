# The positive frame components of the twelfth residual

Assume a [strict Ward solution](../uniform.md) through order eleven with the [common first four corrections](../frame-insertion.md#one-choice-at-order-four), at unit cubic coupling. The physical order-twelve residual has zero value on every positive-frame test of the [invertible-pencil bound](twelve-pencil.md). In particular its image there lies in a space of dimension at most
$$
                         2b_{12,34}+b_{14,32}.                    \tag{1}
$$
Here $b_{n,w}$ is the relative plane cohomology dimension in degree $n$ and weight $w$. The remaining tests have no frame insertion. They use the two normal lines at $R=4$ and the repeated-root line at $R=5$. The argument retains all spectral jets, including the nonsemisimple block. It makes no claim that a lower prefix exists or that the frame-free coefficients vanish.

## Primitive projections

Use the [nonlinear frame equation](physical-eleven.md#projecting-the-nonlinear-frame-equation) one order further. Take the bi-invariant projection of the corrected group difference $W$ there and write $P_j$ for its coefficient in primitive degree $f=3,5,7,9$. With $L$ the same projection of the twelfth residual, one has
$$
 \widehat D\sum_{j=j_0}^{11}\lambda^j P_j
              =\lambda^{12} L\pmod{\lambda^{13}},\qquad
 j_0=5,5,6,7
                        \quad(f=3,5,7,9).                       \tag{2}
$$
The last coefficient is taken modulo $Q$-boundaries. Indeed a positive-loop contact with two differences starts at order thirteen. In the change by $V=KU$ through order twelve the derivation rule on the quadratic bracket is needed only through order two, where both positive terms are Hamiltonian derivations. Terms involving $V$ times $DU$ start at fifteen. The coefficients of $W$ through order seven are harmonic since $DU$ starts at order ten. These account for both factors of every quadratic contribution through twelve. No two positive group cohomology degrees sum to $3,5,7,9$. The early zero assertions for $f=7,9$ are the [four- and six-input results](../frame-insertion.md#four-and-six-inputs).

Lift (2) as in [the supported linearization](physical-higher.md#the-four-projected-equations). An input at $T=2j-3$ has ordinary degree $T+11-f$ and the output has degree $33-f$. The smallest integrated length is eight. In the necessary input degrees the puncture vanishes by [the frame formula](frame.md). At $T=7,11$ the possible puncture degrees are $9-T+\{0,7,9,16\}$. At $T=9,13$ none occur, and at $T=15$ they are $-3,4,6,13$. All later degrees in use exceed eighteen. Thus (2) holds simultaneously on the supported cochains and $[L]$ is the projected global residual there.

Complete on the [fixed slices](physical-pencil.md#a-fixed-slice-with-only-three-supports) after forgetting the other seven supports. At a free coefficient, write $e$ for the number of nonlinear and scalar linear vector ghosts together. The plane weight and degree are
$$
                    w=2(T-R),\qquad n=5-f+2R-e.                  \tag{3}
$$
For an output add one to $n$. Use the [regular transfer](plane-transfer.md#the-normal-index-and-the-coefficientwise-plane-operator) and the [normal derivative bound](physical-eleven.md#a-bound-on-the-number-of-normal-derivatives). In particular $R$ cannot decrease. At a fixed index all positive operators differentiate only the plane. Setting the linear ghost $z$ equal to zero leaves the classical normal complex and the coefficientwise plane operator. A word on this quotient with positive perturbative order increases plane degree by at least one, since it has one fewer homotopy than positive operators. In fact the plane perturbation is linear over the normal coefficient ring and its degree on plane cohomology is one after transferring **only the plane**. The normal differential itself is left untouched.

The [degree replay](physical-twelve.log) uses the [known plane ranks](../planar-chains.md) and the [universal low degrees](planar-low.md) at weight 38. The rows through the required index ceilings are

| $f$ | Ceiling | First $T$ used | $(T,R,n,w,e)$ |
|---:|---:|---:|---|
| 3 | 5 | 11 | $(11,4,9,14,1),(15,4,9,22,1),(19,5,11,28,1)$ |
| 5 | 5 | 7 | $(9,5,7,8,3),(9,5,10,8,0)$ |
| 7 | 7 | 13 | $(13,6,9,14,1),(17,6,9,22,1)$ |
| 14 | 10 | 13 | $(13,9,7,8,2),(17,10,9,14,2)$ |

For $f=3,7$ first remove the two earlier terms exactly as [at order eleven](physical-eleven.md#removing-the-first-two-projected-coefficients). This works also for $N=4,f=7$, since the [first pair calculation](physical-higher.md#local-rows-and-the-first-coefficient) includes that chart. All subsequent terms arising from those primitives are retained. The last row requires a separate pair argument below.

## Degrees three and five

At $f=3,R=4$ the target has $n=9$. Only index four can enter. The two source terms have $n=9$ and cannot return to nine after setting $z=0$. At $R=5$ the target has $n=11$. The fixed-index source likewise has $n=11$ and is excluded. The two index-four terms on the repeated-root chart are the same as in [the earlier degree-three calculation](physical-eleven.md#the-degree-three-frame-component). Write $J$ for the number of normal letters including the traceless coordinate and $z$. The sources have $J\ge4$. Every contribution with index gain one has $J\ge5$ by that calculation, independently of the length of the perturbative word. The detecting summand has $J=4$, so this component vanishes.

At $f=5$ only index five is needed. On setting $z=0$ the two sources have plane degrees seven and ten. For the degree-seven source the remaining normal degree is three, and at a fixed index the plane perturbation acts on the normal complex by multiplication by scalar invariant functions of $M$. To see the degree assertion directly, first project away the $z$ ideal in this associated graded. It is a subcomplex, and on invariants the inclusion of the $z$-independent coefficients splits that projection for the classical differential. Transfer the plane alone. Every positive term in this transfer has plane degree one and leaves normal degree unchanged. Further normal homotopies on a word of $l$ such terms can lower normal degree by at most $l-1$ and leave the plane degree raised by $l$. Thus the degree-ten source is excluded and the degree-seven source would require $l=2$. On the $z$-free quotient the intervening plane maps would have to pass through a degree-eight absolute plane class of strictly higher weight than eight and strictly lower weight than 32, at the same index. These groups vanish by the stated ranks. Thus the degree-five test is zero.

## The product of degrees five and nine

Start with (2) for $f=9$. Its coefficient $P_7$ is globally closed in degree thirteen at weight fifty-five. The positive components under the normal frame $SL_3$ are zero on global support. For degrees three and eight use ordinary vanishing through eleven and absence of puncture in degrees nine and four, by [the lower-group calculation](toric.md#lower-global-groups-at-weight-fifty-five). For degree five the target is supported degree eight. Its classes all come from puncture degree seven. The operation $\Delta_9$ takes that puncture group isomorphically to degree minus two, since it extracts the degree-nine transgression over the relative plane class of degree nine and weight 22. This follows from the [puncture frame transgressions](frame.md#lifting-both-frame-classes). The connecting map there is injective by ordinary vanishing in degree minus two. Thus $\Delta_9$ is injective on supported degree eight. But $\Delta_9\Delta_5[P_7]=-\Delta_5\Delta_9[P_7]=0$ by [frame composition](doubles.md#removing-the-larger-frame-degrees) and vanishing of supported degree four. Restriction of the degree-five primitive to the normal group is nonzero by the cubic Chern polynomial.

The frame-free term of $P_7$ is exact on each of our completed slices as well. The [list](physical-twelve.log) in (3) has $R=7,11,12$. At seven the [global normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) gives signed count $11-14-1=-4$ and puncture combination $3(11-7-1)=9$. This kills the group after $H$. At eleven and twelve one needs $e\ge11$. Even allowing three scalar ghosts, $h+1$ distinct nonlinear modes do not fit in weight $2R$ for any listed degree. In using $H$ here one takes the moving normal comparison on a globally closed term, as in [the first-term test](physical-pencil.md#the-first-term-is-locally-exact). The linear ghost components are detected by restricting the moving normal group to the corresponding stabilizer, and vanish by the positive-frame result just proved.

Make the moving $SL_3$ substitution on the whole equation before completing on the fixed slice. The normal group preserves the three supports. On the family use the conjugated grounded differential, including the group differential. Through order four it is the original grounded differential plus the group differential, by [relative insertion](../frame-insertion.md#projection-to-a-group-degree) on the first four coefficients and [subdivision at a grounded insertion](../grounded-contact.md#the-five-translations). For the latter, the distinguished vertex compensates the marked momentum and its uncontracted inputs are untouched. The fifth-order term need not commute with the frame substitution.

The moved $P_7$ is exact by the preceding two paragraphs and the de Rham decomposition of the normal group. Subtract the **full conjugated differential** of its primitive starting at order seven. This removes the whole first term before taking the degree-five component. In particular the fifth-order operator now has no input in the equation at twelve. The remaining terms of the equation commute with taking that component. The output is the product of the two ambient primitives by composition and the restriction of the cubic Chern polynomial.

In this projected equation the new term at eight is closed. To evaluate it, apply the degree-five operation to the **global pair** $P_7+\lambda P_8$ modulo $\lambda^2$. This pair is exact after projection, since its two successive groups are supported degree eight at weight fifty-five, where the first class was just proved zero, and supported degree ten at weight sixty-five. The latter vanishes by [ordinary vanishing through eleven](../eight-frame.md) and [zero puncture at plane weight 26](../planar-chains.md). Restricting the pair and comparing with the subtracted one leaves the usual ambiguity $V_J u$ for a closed local antecedent, as in [the earlier pair argument](physical-higher.md#removing-the-seven-letter-plane-row-of-the-second-coefficient). In (3) this antecedent has $T=11,f=15$. There is no row through index nine, and larger indices cannot enter. Thus the first term of the degree-fourteen row is zero through nine. In index ten it has no free component by the same table. The only remaining source is now at the target index ten with plane degree nine. It cannot give nine again after setting $z=0$. This proves vanishing on the degree-fourteen test.

## A map of the normal complex at degree seven

In the $f=7$ equation the final target has $R=7,n=11,w=28,e=2$. Every source in the table has $R=6,n=9,e=1$. Perform the plane transfer first: choose representatives, projection and a square-zero homotopy on the classical plane complex, independent of all normal variables. They extend with tensor signs across the classical normal differential. The finite perturbation expansion on plane cohomology gives a new square-zero differential through the required orders. Its positive terms are compositions of positive operators separated only by plane homotopies. Each term with $\Delta R=1$ has at most one normal derivative, since there is exactly one positive operator with an index increase and all others are linear over the normal coordinates.

We claim the effective maps from the two source plane groups to the target group anticommute with the classical normal differential. Indeed all intermediate plane weights at index seven are $16,20,24$, with zero groups. At index six the intermediate weights are $18,22,26$. Only weight 22 can occur, with degrees nine and twelve. An intermediate map at index six from weight 14 to 22 uses order two. Through order two the regular transfer gives derivations, since the differential order is at most one and the unit is killed. At fixed index these differentiate only a plane coordinate. A plane-degree-preserving term would be an equivariant linear substitution between binary Hamiltonians of different degrees, which is impossible. A term decreasing the degree would require a constant equivariant output on a nontrivial plane representation. Thus the positive terms in those orders have plane degree exactly one, by $\Delta C=1$ and nonnegative linear ghost count. The order-two plane transfer also has degree one and cannot land in nine or twelve. This proves the claim by the square-zero identity. The argument works on all normal arguments before taking invariants: equivariance preserves their charge, and the index difference is computed by the change in normal weight. For an arbitrary charge the difference between half the auxiliary weight and one third of the normal Taylor weight is a constant multiple of that charge by [the lift formula](resonances.md#a-normal-lie-algebra-on-a-spectral-chart).

Consequently it suffices to evaluate two first-order operators of normal exterior degree one on closed normal representatives. More explicitly one can first discard the indices below six in the transferred equation by subtracting full boundaries successively, since the table has no possible free class there. At six the two source terms are closed separately by the intermediate calculation. No other plane groups occur there at the input degrees. At seven the intermediate plane groups are zero. Hence there are no further normal homotopies between these source and target maps.

For $N=3,4$ use as linear even coordinate the coefficient of $PQ$ giving the varying commutator, along with the linear ghost of the same Hamiltonian. At $N=2$ use the traceless coordinate as above. Let $J$ count these coordinates and the nonlinear letters of both parities. The classical normal differential raises $J$ by one. Each component of either transferred operator at fixed increase in $J$ is a chain map with the graded sign.

The source and target bounds are
$$
\begin{array}{c|r|r|r}
 N&J_{\rm in}\text{ at least}&J_{\rm out}\text{ at most}
                           &\text{possible increases}\\\hline
 2&6&6&0\\
 3&4&5&0,1\\
 4&3&3&0 .
\end{array}
$$
For the source, the [low ranks](physical-twelve.log) in degrees one and two of $\ker H$ at $R=6$ exhaust the dimensions below the indicated bounds after reduction modulo the local parameter. The zero-ghost group is detected in degree one and the one-ghost group splits between degrees one and two. A possible additional scalar linear ghost only increases $J$. At the collision the test uses the [full raising matrix and nilpotent differential](doubles.md#the-remaining-ranks), checking the expected raising rank. Multiplication by the parameter raises $J$, so the same vanishings hold on the full complex by induction. For the target, apply $H$ at $z=0$. This preserves $J$ and the [graded minors](twelve-pencil.md#homogeneous-maximal-minors) in exterior degree three give the indicated bounds by adding three to their target grades. The result of the two maps together is the physical projection and so lies in spectral torsion. Each term is nondecreasing in $J$, since an index gain requires at least one nonlinear letter and at most one normal derivative is allowed. At the collision the gain is strictly positive: one derivative and one coefficient would intertwine binary degrees $2i+2$ and $2i+4$ at indices $i,i+1$, also for $i=0$. This excludes $N=2$.

## The low-degree derivations

At $N=3,4$ include the Hamiltonian $PQ$ in the cyclic algebra for the linear coefficient and ghost. The differential is now exactly the quadratic cochain differential on the odd and even copies, after the choice of linear coordinate above. A first-order operator is multiplication by its value on one plus a derivation. At $\Delta J=0$ there is no multiplication term of the required weight. At $\Delta J=1$ only $N=3$ is needed. Multiplication would have to be by the odd coefficient of $(PQ)^2$, which is not closed since $[P^3,Q^3]=9(PQ)^2$. Applying the chain identity to one excludes that term.

The derivation sends a generator to a linear or quadratic monomial, adds one exterior letter, preserves charge and increases auxiliary weight by two. Only source generators of weight at most twelve can occur on the input. The classical differential preserves weight and all generator weights are nonnegative, so the commutation equations on those generators are closed using outputs through weight fourteen. Write $Q_N$ for that differential. The [finite matrices](physical-twelve.py) give

| $N$ | Output length on generators | Allowed coefficients | Rank of $[Q_N,-]$ at least | Independent boundaries at least |
|---:|---:|---:|---:|---:|
| 3 | 1 | 39 | 39 | 0 |
| 4 | 1 | 31 | 31 | 0 |
| 3 | 2 | 938 | 860 | 78 |

To reproduce the columns, send one generator to one allowed monomial and supercommute with the differential on every generator through weight twelve. The differential uses coefficient $iv-ju$ for the bracket of labels $(i,j),(u,v)$, with alternating odd and symmetric even slots. In the last column use commutators with the degree-zero derivations sending a generator to a single generator of weight two higher. The integral ranks are bounded below by reduction modulo $1009$. The two successive commutators compose to zero by $Q_N^2=0$, so all closed quadratic terms here are exact and every closed linear term is zero. The resulting primitive on the generators suffices on every input word by the derivation rule, since no higher generator enters its differential. This excludes the last two rows of the normal bound.

Finally, degrees three and five also detect the possible planar partners of the frame-free terms. In the [basic frame model](generic.md#forgetting-the-plane-support-in-positive-index) the degree-three differential is the planar curvature polynomial. Here the lower relative groups which could kill planar degrees nine or eleven by this polynomial vanish at the indicated weights. Thus zero on the positive-frame components leaves only the two relative degrees appearing in (1).

Run `python3 -IB physical-twelve.py | cmp - physical-twelve.log` here, together with the graded minor replay.
