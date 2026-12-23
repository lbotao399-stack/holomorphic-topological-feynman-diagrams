# The lower interactions on the mixed pencil

For the [common solution through six](frame-insertion.md), consider the image of the physical residual $R_7$ on the [open of map rank at least four](mixed-gluing.md). The frame-degree-seven coefficient is given by a **single derivation** on closed scalar cochains. Its component of scalar exterior count three vanishes. We give the test for count seven and the two-step test for frame degree five with the same lower choices.

## Passage to the regular frame

Use the Hamiltonian derivations $V_J,V_K$ of [the jet calculation](origin/physical-pencil.md#transferring-the-previous-two-equations). From the [three projected equations](frame-insertion.md#projection-to-a-group-degree) take $A$ to lift $\Delta_h I_5/(14\,155\,776\pi^{10})$ and $B$ to lift $\Delta_h I_6$ to ordinary cochains with support on $f=0$. Here $B$ denotes the lift, independent of the notation for the third correction. Use group factors on the right, with the common orientation sign of the five-translation comparison. The required degrees and principal weights are

| Frame degree $h$ | $A$ | $B$ | Residual |
|---:|---|---|---|
| 5 | $(13,35)$ | $(15,45)$ | $(18,55)$ |
| 7 | $0$ | $(13,45)$ | $(16,55)$ |

In fact $\Delta_7 I_5=0$ as an integrated cochain. Both nonzero lower lengths are at least eight. The [puncture degrees](origin/frame.md) at weight $35$ are $2,9,11,18$, there are none at weight $45$, and at weight $55$ they are $-2,5,7,14$. Thus the comparison on $A$, on $B$ and its outgoing equation and on the residual is an isomorphism in each required degree. The same argument as for [the two exceptional pencils](origin/physical-pencil.md) gives
$$
 QA=0,\qquad QB=-V_J A,\qquad
 [\Delta_h R_7]=[V_J B+V_K A].
 \tag{1}
$$

Keep the first jet in the open of map rank at least four, with support in the common-factor component. The comparison forgetting this further support is an isomorphism by the [contraction off the integrable locus](mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit). This contraction does not use a special ordinary degree. All derivations extend by the quotient rule on the augmented localization complex, and the maps forgetting supports commute with them. Hence one can lift (1) through this comparison too. In detail, match the first cochain up to $Qe$, match the second with the induced change $V_J e$, then adjust the second by a closed class. Exact changes of the second only change the residual by a boundary. The signs follow from $QV_J+V_JQ=0$ and $QV_K+V_KQ=-V_J^2$.

Use the [intrinsic projection](mixed-frame-image.md) by first taking the group coefficient on the global complex, then working at the fixed mixed representative. On the formal chart the additional support is in the $22$ normal coordinates. The transverse coefficient $a=h_{0,2}$ stays regular. Restriction to the formal neighborhood in ambient jet coordinates still carries the three derivations. A single variation is continuous for the completion and increases each pole order by at most one. At this stage no tangency to a smaller slice has been used.

## Eliminating pairs with both variations

For this calculation only, let $t$ record insertion order modulo $t^3$. On regular formal coordinates
$$
 (Q+tV_J+t^2V_K)^2=0,\qquad
 (Q+tV_J+t^2V_K)(A+tB)=t^2(V_JB+V_KA).
 \tag{2}
$$
The first identity is the jet Jacobi identity. Its use here includes both orders of the first variation.

In the [fixed representative](mixed-support.md#the-supported-pairs-at-the-fixed-representative) first use the tangent pairs and the supported pairs. Afterwards use the ordinary pairs for the nonlinear scalar lift. At each step write each old pair as $r,Qr$ and keep the chosen lifts of the remaining coordinates. Replace its second member by
$$
                  (Q+tV_J+t^2V_K)r.
$$
Here and at later steps the differential in this formula is the one in the current coordinates. The substitution reduces to the identity modulo $t$, so it is invertible by two successive substitutions. The pair is still exact for the new differential. For an even supported partner this substitution gives an invertible change on localizations as well, by the finite inverse expansion modulo $t^3$. It leaves the support radical unchanged. For the last ordinary pairs, the first members may be chosen in the kernel of restriction to the scalar lift. Indeed the linearized kernel consists of exact pairs. Lifting the scalar generators and inverting the linear splitting successively in the number of jets gives the corresponding formal coordinates, exactly as in the [fixed-slice comparison](origin/physical-pencil.md#a-fixed-slice-with-only-three-supports).

Set ordinary pairs to zero. For supported pairs use the **inclusion** multiplying by their product of odd members divided by their product of even members, with the support shifts. This is a chain map since multiplication by either member annihilates the supported residue. At $t=0$ these maps are the previously proved comparisons. Filtering by the three powers of $t$ gives the same comparisons with (2). Equivalently one lifts the first two equations along each inclusion as in (1), retaining all induced changes. The term of order two introduced on the left changes the detected right-hand class only by the undeformed differential. Thus the resulting operator on scalar coefficients is a differential by derivations, with no extra scalar multiplication term from a supported residue. The comparison uses finite poles at each step. Formal substitutions are continuous in the remaining coordinates. After projection, fixed excess and scaling make every coefficient finite by the [scalar weight table](mixed-support.md).

Write the resulting differential on the regular scalar complex $C$ as $D_0+tD_1+t^2D_2$, with $D_0$ the [ordinary scalar differential](mixed-moment.md). Here $D_1,D_2$ refer to insertion order. They are unrelated to the curvature coefficients in the [radial tower](mixed-tower.md). The construction is homogeneous by taking homogeneous splittings. The first variation increases principal weight by ten and degree by three, and the second by twenty and five. Both statements follow from the integrated bracket and the five-translation comparison, or by counting the inputs and derivatives of the Euler variations. The fixed-frame scaling $S$ differs from principal scaling by a determinant-one action. Thus the increments in $(S,e)$, with $e$ excess, are $(10,7),(20,15)$. The same increments hold after the substitutions since each occurrence of $t$ compensates for $(10,8)$ in $(S,e)$ relative to $Q$.

On every scalar monomial $2S-e$ is the exterior count modulo four. Hence $D_1,D_2$ change that count by $13,25$ modulo four respectively. A derivation lowers the count by at most one. Consequently **each increases the count by at least one**. This observation applies to the transferred derivations before taking cohomology.

## The three tests

In the regular scalar complex at ordinary degree $d$ and weight $5T$ with no remaining group factors one has $S=5T$, $e=5T-d+8$. Write $H^n(C;e)$ for its cohomology in exterior count $n$ at this scaling and excess. The incoming excess is $e+1$.

* For $h=7$ there is just a closed second term at $(S,e)=(45,40)$, with possible counts $2,6,10$. The [two-exterior calculation](mixed-insertion.md#two-exterior-letters) gives $H^2(C;40)=0$. Subtract its ordinary scalar primitive under $D_0$. By (2) the residual changes by a boundary, and the remaining terms start at count six. The count-three component of the degree-seven residual is therefore zero. Removing $H^6(C;40)$ or its image for this input would remove count seven as well.
* For $h=5$ the first and second terms have $(S,e)=(35,30),(45,38)$. Both have count zero modulo four. The first count-zero term vanishes because localization on the ordinary commuting coefficients is injective and the [punctured group](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex) is empty in count zero. The second count-zero term is closed for the same reason, since $D_1$ raises count and the first term starts at four. It too vanishes. To remove count five from the residual it suffices to remove the first count-four class, subtracting its primitive with the induced second term in (2), and then remove the second count-four class. The latter is closed after the first removal. All higher terms give at least nine exterior factors.

These are tests on restrictions of a fixed physical residual. None of the local primitives used to compute a restriction needs to be added to the global bulk interaction.
