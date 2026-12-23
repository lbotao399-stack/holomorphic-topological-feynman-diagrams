# The ninth and tenth physical residuals on the invertible pencils

Fix the [calibrated strict branch](../uniform.md) at unit cubic coupling. Take any solution through order $k-1$ for $k=9$ or $10$, with the common relative choice of the first four corrections from [the frame insertion calculation](../frame-insertion.md#one-choice-at-order-four). Then **the physical residual at order $k$ restricts to zero on the whole invertible three-space pencil open**, including nondiagonal matrices and the length-two torsion test. This is a conditional support reduction. It does not construct the requisite lower solutions or remove the residual on other strata.

The global-image tests are [the two scalars at nine](nine-pencil.md) and [the five components at ten](ten-pencil.md). They extract a single frame primitive of degree $f=3,7$ respectively, then a planar class of weight twenty-two and degree nine. On the normal complex before applying $H$ they require two nonlinear vector ghosts and no remaining linear ghost. We retain the full spectral parameters rather than evaluating the degree-ten tests only on semisimple matrices.

## The four projected equations

Write $S_j$ for the coefficient of $\lambda^j$ after substituting $u=14\,155\,776\pi^{10}\lambda^3$, including its sign and all numerical factors. Write $D_i$ for the coefficients of the [grounded linearization](../grounded-contact.md) at the prefix through four, with $D_0=Q$, $D_1=V_J$, $D_2=V_K$. Thus $\widehat D=\sum_{i=0}^4\lambda^iD_i$ squares to zero modulo $\lambda^5$. In particular $D_3$ includes the differentiated two-loop contact and its order in the Taylor letters is at most three.

On integrated symbols first form
$$
             P_i=\Delta_f S_{k-4+i},\qquad 0\le i\le3,
$$
using [group differentials on the right](../frame-insertion.md#projection-to-a-group-degree). Write $L$ for the same projection of the order-$k$ residual, with its power of $\lambda$ stripped. The four equations and their residual have the form
$$
    \widehat D(P_0+\lambda P_1+\lambda^2 P_2+\lambda^3 P_3)
                    =\lambda^4 L\pmod {\lambda^5}                 \tag{1}
$$
where the last coefficient is taken modulo a $Q$-boundary. In the integrated version use the integrated linearization. Indeed every contact involving just the first four corrections is independent of the frame shift, by subdivision on the classical vertices and the relative insertion property on the other varied vertices. With one later correction, projection acts only at that vertex. At order ten the possible preceding fifth-order term has $\Delta_7 S_5=0$ already as an integrated symbol by the [six-input theorem](../frame-insertion.md#four-and-six-inputs).

The only term with two later corrections is the self-bracket at order ten. On the moving group write $U=S_5^g-S_5$, where $S_5^g$ denotes the full frame substitution. This is closed for $Q+d_g$ because $QS_5$ is independent of the frame shift. It has no degree-zero group component by invariance. Substitution commutes with the bracket since it is a linear change followed by an additive shift independent of the fields, compatible with spatial derivatives of the differentiated vectors. The degree-seven projection of the term linear in $U$ is zero by $\Delta_7 S_5=0$. The bracket of $U$ with itself has zero projected class because on the tensor product cohomology its group part is a product of positive degrees of $H^*_{\rm dR}(SL_5)$, and no such pair sums to seven. The bracket descends by Jacobi and differentiation of the group product. This proves (1) also in this case.

Lift (1) to absolute cochains supported at $F(0)=0$, writing the same letters for the lifts. Here are the pairs of principal weight divided by five and ordinary degree.
$$
\begin{array}{c|ccccc}
 k &(T,d)_{P_0}&(T,d)_{P_1}&(T,d)_{P_2}&(T,d)_{P_3}&(T,d)_L\\ \hline
 9 &(7,15)&(9,17)&(11,19)&(13,21)&(15,24)\\
10 &(9,13)&(11,15)&(13,17)&(15,19)&(17,22)
\end{array}
$$
Both projection maps, from supported to ordinary and from ordinary to integrated cochains, intertwine the differential by [the jet identity](../grounded-contact.md#the-five-translations). The translation lengths are at least eight. For each $P_i$ we need surjectivity on cohomology at its degree and injectivity one higher. For the support map these both require only vanishing of the [puncture](frame.md) in that degree. At $T=7,11$ the puncture degrees are $9+a-T$ for $a=0,7,9,16$. At $T=9,13$ the puncture is zero by the planar ranks. Above $T=12$ all degrees above eighteen vanish. At the final degree the comparison is an isomorphism. In particular no injectivity at $(11,15)$ is needed.

For clarity, lift through one map at a time. Once all earlier coefficients agree after projection, the next right hand side is closed by $\widehat D^2=0$ and exact after projection. Lift a primitive by injectivity, match the difference class by surjectivity and remove the remaining boundary on the projected side by a full $\widehat D$-boundary in that filtration. This preserves all earlier equations and changes the last residual only by a $Q$-boundary. This argument proves the simultaneous lift, with the two-loop contribution included.

## Local rows and the first coefficient

Use the [fixed slice](physical-pencil.md#a-fixed-slice-with-only-three-supports) after forgetting support except in the three normal constants. Complete at each required semisimple point, keeping the full traceless block at $N=2$ and the ordered spectral parameter at $N=3,4$. The $N=4$ comparison is the same distinct-root argument, using its cyclic Hamiltonians as in [the paired test](paired-pencil.md#the-fixed-slices-of-the-first-term).

On the slice count the scalar linear ghost degree by $a$, the nonlinear exterior normal degree by $h$, and planar degree by $n$. Thus $a=0,3$ at $N=2$ and $a=0,1$ at distinct roots. For a closed coefficient in the gradings of $P_i$, the [block calculation](paired-pencil.md#the-fixed-slices-of-the-first-term) gives
$$
                 w_{\rm plane}=2(T-R),\qquad n=5-f+2R-h-a .
$$
The [complete enumeration](physical-higher.log) uses the two planar translations, the known planar ranks and the cost of $h$ distinct normal labels. It gives the following upper list for both orders. Rows refer to a coefficient after it has become closed, or to a cohomology representative in the transfer below.

| Coefficient | $(T-R,n,h+a)$ |
|---|---|
| $P_0$ | $(4,7,1),(0,7,9)$ |
| $P_1$ | $(4,7,5),(4,10,2)$ |
| $P_2$ | $(7,9,1),(4,10,6),(4,7,9)$ |
| $P_3$ | $(7,12,2),(7,9,5),(4,10,10)$ |

The first term $P_0$ is exact in the completed supported complex. For $k=9$ this is [the local vanishing at $T=7$](physical-pencil.md#the-first-term-is-locally-exact), applicable to any such global closed term. For $k=10$ use the same moving normal frame argument on the global closed term at $T=9$. The scalar degree-one component is zero and the ordinary restriction satisfies $\delta[P]=0$, hence is detected by $HP$. At $R=5$ the [normal projection](eight-pencil.md#the-normal-projection-at-arbitrary-weight) has Taylor weight fifteen and signed form count $-2$ after $H$. Their combination $15+3(-2)=9$ is positive, so the [puncture bound](scalar-normal.md#the-puncture) gives ordinary cohomology, necessarily zero at this count. At $R=9$ only $N=2,h=6,a=3$ is possible. The group on $\ker H$ in exterior degree seven has zero generic rank and the incoming differential has full generic rank three even at the collision. For the latter the bracket rank on charge zero is three and suffices by the [nilpotent triangular bound](doubles.md#the-remaining-ranks).

Choose a local primitive $P_0=Qe$ in the indicated weights and subtract $\widehat D e$ in (1). This sets the first term to zero, with a closed first remaining coefficient
$$
                          P'_1=P_1-V_Je .
$$
The induced corrections in the next two coefficients must be retained. The residual changes by a $Q$-boundary. All completions, including this subtraction, are legitimate by the [finite-order extension](../grounded-contact.md#supports-and-completions).

## Removing the seven-letter plane row of the second coefficient

Here $R=5,7$ for $k=9,10$ respectively. In the row $n=7$, $h+a=5$ there are three possibilities. For $h=4,5$ use ordinary normal cohomology, since the local correction need not have the global $\delta$ property. On the invariant complex ordinary degree $h$ splits as the cohomologies of $\ker H$ in degrees $h$ and $h+1$, using $H\delta+\delta H=2R$ and the [two projectors](resonances.md#positive-weights-and-the-plane-constant). Their generic groups vanish, as four distinct positive diagonal indices already cost ten in index units. The following ranks from degrees $3,4,5$ in $\ker H$ suffice. A dash marks an unneeded entry.

| $(R,N)$ | From 3 | From 4 | From 5 |
|---|---:|---:|---:|
| $(5,2)$ | — | 1 | 0 |
| $(5,3)$ | 26 | 1 | 0 |
| $(7,2)$ | — | 56 | 1 |
| $(7,3)$ | 415 | 68 | 1 |
| $(7,4)$ | 26 | 1 | 0 |

These are [modular lower bounds](physical-higher.py) at $1009$ equal to the generic ranks. At the double root the bracket bound again suffices. Thus the detecting groups are torsion-free and zero.

The remaining case is $N=2,h=2,a=3$. To treat it we first show
$$
                            \Delta_3[P_0]=0                       \tag{2}
$$
on **global supported cohomology**. At $k=10$ the target is $H^{10}_{F(0)=0}(E)_{45}=0$. At $k=9$ the ordinary image is zero by $\Delta_3^2 S_5=0$ on integrated symbols. Indeed on an invariant differentiated symbol the operation is contraction by the same invariant exterior three-cycle twice. The resulting wedge is zero even before imposing closure. Translation comparison in ordinary degree twelve uses integrated length seven here. To justify this shorter step, one may instead take the top translation projection at this degree by the [momentum lemma](../../curvature-coupling/third-order/uniqueness/README.md#a-momentum-vanishing-lemma): with a form slot the same depth proof leaves just the five-translation row. The details of the degree-twelve step are given below.

The possible kernel in (2) at $k=9$ comes from puncture degree eleven at weight thirty-five. On that group $\Delta_9$ gives an isomorphism to puncture degree two: by [the puncture transgressions](frame.md#lifting-both-frame-classes) it takes the degree-nine primitive times the relative plane class to the plane class, up to a nonzero constant. This follows also from the triangle identity under an additional left frame change, since the block connection stays fixed in the moving frame and the degree-nine pure gauge term is primitive. The connecting map on degree two is injective since ordinary $H^2(E)_{35}=0$. But $\Delta_9\Delta_3[P_0]=-\Delta_3\Delta_9[P_0]=0$ by [frame composition](doubles.md#removing-the-larger-frame-degrees), as $H^6_{F(0)=0}(E)_{35}=0$. Naturality of the support sequence now proves (2).

Apply the ambient degree-three operation to the **pair** $P_0+\lambda P_1$ modulo $\lambda^2$. It is defined on pair cohomology since the moving frame commutes with $Q+\lambda V_J$ by the varied linear-insertion property of $J$. This holds on the augmented support complexes by differentiating the substitutions. By (2) the result has a representative $\lambda Y$ with $QY=0$ globally. Restrict the frame to the subgroup $SL_2$ of the repeated normal block. The primitive restricts by a nonzero scalar, since the second Chern polynomial restricts to the second Chern polynomial of this block. The subgroup preserves the three normal supports and the semisimple point of completion. After passing to the slice, taking this frame component of a closed ordinary cochain detects precisely its $a=3$ component, with $z$ now set to zero, by [transporting the linear ghost](physical-pencil.md#the-first-term-is-locally-exact).

Locally the original pair is represented by $\lambda P'_1$. Thus the degree-three subgroup component of $[P'_1]$ agrees, up to the common nonzero factor, with the restriction of $[Y]$ modulo the image of $V_J$ on closed local classes of degree $d(P_0)-4$. This follows from the exact sequence of the pair complex. An exact difference $\lambda Z=(Q+\lambda V_J)(u+\lambda v)$ gives $Qu=0$ and $Z=V_Ju+Qv$.

For $Y$ the needed component has $n=7,a=0,h=2$ at $R=T-4$, where $T=9,11$ is its weight divided by five. Since $Y$ is global, the normal projection after $H$ has negative signed count and the puncture combination $3(T-R-1)=9$. The component vanishes. For a possible antecedent $u$ put $T_0=7,9$ respectively. The [degree check](physical-higher.log) leaves only $R=T_0,n=7,h=5$ in scalar degree zero. All other rows have three $z$ letters. A single regular derivation can remove only one such letter. In the scalar degree-zero row it cannot keep $n=7$ and change the planar weight from zero to eight. Indeed a planar-count-preserving term either leaves the plane alone or replaces a single planar mode by an equivariant linear map of the same Hamiltonian degree. The [fixed-slice derivation](physical-pencil.md#the-hamiltonian-derivation-on-the-second-term) can be chosen equivariant for the physical planar $SL_2$. This excludes the remaining $a=3$ component of $P'_1$.

### Short global degrees used in (2)

For the absolute ordinary group at weight thirty-five in degree twelve only **injectivity** of the translation comparison is needed. A projected boundary in length seven can be subtracted upstairs by lifting its six-letter primitive as the product of all five translation letters with a differentiated-vector representative. This uses only the chain identity and existence of a representative, not a cohomology comparison in length six. With top projection zero, filter the remaining cocycle by the number of nontranslation letters as in [the five-translation proof](../../curvature-coupling/third-order/constant-forms/tower/translation.md#1-five-translations-on-chains). At total degree twelve this number is at least seven. The leading Koszul cohomology is concentrated in the row of five translations, modulo total momentum, where the projection is zero. Subtract its Koszul primitive and proceed to higher nontranslation count until the cocycle is exhausted. This proves the required injectivity.

For the ordinary groups in degrees two and six at weight thirty-five and degree ten at weight forty-five, use [the lower-degree argument](toric.md#lower-global-groups-at-weight-fifty-five) with $T=7,9$ respectively. With at most four nontranslation inputs the common annihilator requires exponent $(T+w)/2>w$ for $w$ form slots. Starting with five inputs the relative translation row leaves only five translations. In total degree ten at $T=9$ the five remaining inputs include a form by parity. On balanced waves the five momenta span at most four directions and the exponent after removing translations is $(11+w)/2>w$, again impossible. Taking linear-field cohomology first gives the stated absolute vanishings. The adjacent puncture degrees for supported degree six at $T=7$ and degree ten at $T=9$ vanish.

## Transfer through the grounded two-loop operator

The remaining local equations begin with $P'_1$. We give the transfer through three more orders, since a two-loop contact on an arbitrary lift of a slice representative cannot simply be restricted to the slice.

Use the [regular fixed-slice projection](physical-pencil.md#a-fixed-slice-with-only-three-supports) $p$ before taking the shift residue. Its kernel is generated by regular pairs $r_i,Qr_i$. There are formal coordinates in which the undeformed algebra is a tensor product of the slice and these pairs, with the three support coordinates identical on the two sides. Here is a construction. Keep the normal constants $v,Qv$ as literal lifts of their images. Choose a linear chain splitting of the remaining generators, possible since the kernel of the linear comparison is contractible. Correct the section on the generators by increasing order in deviations at the point. If the chain identity first fails in order $j$, its defect there takes values in the degree-$j$ part of the kernel and is a cocycle for the linear differential on maps, by squaring both differentials. Contract this kernel by sending $Qr_i$ to $r_i$ and dividing by the positive pair count. Subtracting the contraction of the defect corrects the section at that order and does not modify $v,Qv$. Inverting the resulting coordinate change gives the claimed splitting. Use the two gradings throughout and take equivariant choices under the physical planar $SL_2$ by averaging at each order.

In these coordinates replace the second member of each regular pair by
$$
                    (Q+\lambda D_1+\lambda^2D_2)r_i .
$$
Keep the slice coordinates fixed. This is an invertible regular substitution modulo $\lambda^4$, equal to the identity at $\lambda=0$. Through order two the differential is a derivation, and the new pair ideal is stable since the differential squares to zero through that order. The induced operators of orders one and two on the quotient are regular derivations, denoted $U_1,U_2$. At order three take the coefficient in these new coordinates on functions of the slice alone and project off the pairs. Denote it by $U_3$. It has jet-letter order at most three. Indeed the contribution of $D_3$ is its undeformed restriction to the split coordinates followed by the projection. Every other contribution comes from changing coordinates in a derivation. These operations respect the supports, since $v$ was kept as a slice coordinate. They apply with finite Laurent powers and are homogeneous in block weight and excess. In particular $U_j$ shifts block weight by $12j$.

For the last projection one must ensure that the leading input really lies in the split coordinates. Its part in the pair ideal is $Q$-exact by the pair contraction, so subtract the corresponding full boundary starting at $\lambda P'_1$. In the transformed equations the first two operators already descend on every input. Only the leading input is acted on by the coefficient of order three. This proves the transfer of the residual class, without assuming stability of the pair ideal under the contact itself.

Take the cohomology of the undeformed slice. Use representatives with the top shift residue, decomposed by the scalar linear ghost, the invariant normal complex and the planar complex. A contraction to these representatives can be chosen as follows.

* For nonzero signed shift count use the Euler homotopy of [the fixed-slice residue](physical-pencil.md#a-fixed-slice-with-only-three-supports). This preserves the count, the planar degree and the exterior normal and linear ghost count.
* At shift count zero use the ordinary tensor-product contraction for the planar factor and the remaining normal factor. A planar homotopy lowers $n$ by one and preserves the planar weight. A normal homotopy lowers $h+a$ by one, since here the normal differential raises that count by exactly one. The intermediate count includes all linear ghosts before projecting to their scalar cohomology.
* All homotopies may preserve the two gradings, with the degree adjustment for reversing the differential. In the formal spectral variables only the finite jets needed for the output matter. Equivalently split the continuous linear maps on formal coefficient spaces. At fixed weights and counts they are inverse limits of finite-dimensional vector spaces, with dual ordinary vector spaces. A continuous linear map between such spaces has closed image and admits continuous linear splittings on kernel and image by splitting its algebraic transpose. No splitting as a module over the spectral parameter is required.

Write $K$ for the resulting homotopy, with $dK+Kd=1-ip$ on the slice, where $i,p$ now include and project cohomology representatives. Recursively split each solved coefficient into its free cohomology representative, a primitive of the known right hand side by $K$, and an exact part. Removing the exact part with all its later terms gives the following exhaustive operator words in the last projected equation, with signs immaterial for the vanishing.
$$
\begin{array}{c|l}
 P'_1 & U_3,\quad U_1 K U_2,\quad U_2 K U_1,\quad U_1 K U_1 K U_1\\
 P'_2 & U_2,\quad U_1 K U_1\\
 P'_3 & U_1 .
\end{array}
$$
Here the inputs denote the free representatives in their respective gradings. For the removal of an exact part in the projected equations one may use the induced differential. Its square through order three vanishes because the pair ideal is stable through order two and the undeformed splitting is by complexes. In order three any excursion through the ideal must have one map of order zero and its projection vanishes. This also follows by performing the removals in the full complex first.

## Excluding all words

The target has $n=9$, planar weight twenty-two, $h=2,a=0$ and $R=4,6$ respectively. The derivations $U_1,U_2$ cannot decrease $n$, since the planar vector coordinates are nontrivial irreducible Hamiltonian modules and every other coordinate is a scalar under the physical planar $SL_2$. A count-preserving term preserves planar weight, and each derivation can remove at most one exterior $U,z$ letter. A derivation raising $n$ by one must act on a single planar letter and replace it by two: a single planar factor cannot be an invariant coefficient of a variation on a scalar generator.

Let the signed shift count assign one to each $s,\tau$, with Laurent powers signed. Every derivation lowers this count by at most one. A term of $U_1$ raising $n$ by one and planar weight by $b$ needs shift count increase at least
$$
                              (3b-12)/2 .                         \tag{3}
$$
Indeed its block weight change is twelve. The new planar factors contribute $3b$ to this change, and the only regular nonplanar coordinates of negative block weight are $s,\tau$, each of weight $-2$. The nonlinear normal coefficients have positive block weight and the spectral parameters and linear ghosts have weight zero. The homotopy preserves shift count, and the source and target residues both have count zero.

* From $P'_3$, the rows with $n>9$ cannot contribute. At $n=9$ there are five exterior $U,z$ factors and at least four remain.
* From $P'_2$, the rows with six or nine exterior $U,z$ factors still have at least three after two derivations and one homotopy. The remaining row has $n=9$ and planar weight fourteen. A single derivation cannot preserve $n$ and change that weight. With two derivations, a gain of eight requires one count increase by one and one planar homotopy. By (3) the required shift increase is at least six, which one other derivation cannot compensate.
* From $P'_1$ only $n=10$ at weight eight remains. The words made of derivations need one more planar homotopy than the total increase in $n$. With one homotopy both steps preserve planar weight. With two homotopies a gain of fourteen requires a single count increase by one from $U_1$. Its shift count increase is at least fifteen by (3), impossible with two other steps.

Finally consider $U_3$ on this last row. It must lower planar degree by one and lower $R$ by one. At least one derivative must therefore hit a nonlinear normal letter. Indeed the input is a top residue times a homogeneous normal word, and every regular nonlinear normal coefficient has positive index. Merely multiplying by such coefficients cannot lower $R$. Thus there are at most two derivatives on planar letters. With one planar derivative the removed Hamiltonian has degree at least one, so the weight gain is at most one. With two derivatives of Hamiltonian degrees $i,j$, the output has just one planar factor of degree at most $i+j$ by $SL_2$ equivariance. The weight gain is at most
$$
                         (i+j-2)-(i-2)-(j-2)=2 .
$$
Neither gives fourteen. This last argument uses the order-three bound on the genuine two-loop operator.

Every word therefore has zero projection. The fixed-slice calculation uses the full formal invariant complex at each exceptional spectrum. As in [the paired comparison](paired-pencil.md#the-second-term-and-the-residual), this detects the length-two spectral summand as well as the nilpotent block. By the global-image bounds, both physical obstruction classes under the stated lower-solution hypotheses lift from the complement of the invertible pencil stratum.

Run `python3 -IB physical-higher.py | cmp - physical-higher.log` here for the degree lists, special ranks and operator-word checks. The geometric comparison and the grounded-contact identity are the arguments above and in [the insertion calculation](../grounded-contact.md).
