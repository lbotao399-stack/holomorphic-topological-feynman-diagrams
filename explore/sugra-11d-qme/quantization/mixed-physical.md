# The lower interactions on the mixed pencil

For the [common solution through six](frame-insertion.md), consider the image of the physical residual $R_7$ on the [open of map rank at least four](mixed-gluing.md). The frame-degree-seven coefficient is given by a **single derivation** on closed scalar cochains. All its components vanish. The two-step calculation below removes exterior count five in frame degree five for the same lower choices.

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

* For $h=7$ there is just a closed second term at $(S,e)=(45,40)$, with possible counts $2,6,10$. The [two-exterior calculation](mixed-insertion.md#two-exterior-letters) gives $H^2(C;40)=0$. Subtract its ordinary scalar primitive under $D_0$. By (2) the residual changes by a boundary, and the remaining terms start at count six. The count-three component of the degree-seven residual is therefore zero. The [six-exterior calculation](mixed-six.md) and [ten-exterior calculation](mixed-insertion.md#ten-exterior-letters) give $H^6(C;40)=H^{10}(C;40)=0$. Thus $B=D_0 e$ for a regular scalar primitive and $D_1 B=-D_0D_1 e$. In particular count seven vanishes.
* For $h=5$ the first and second terms have $(S,e)=(35,30),(45,38)$. Both have count zero modulo four. The first count-zero term vanishes because localization on the ordinary commuting coefficients is injective and the [punctured group](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex) is empty in count zero. The second count-zero term is closed for the same reason, since $D_1$ raises count and the first term starts at four. It too vanishes. The [two normalized ranks](#four-exterior-letters) give $H^4(C;30)=H^4(C;38)=0$ at these respective scalings.

## Four exterior letters

For these two groups $T=7,9$ and $e=4T+2$. The [punctured calculation](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex) has excess at most $4T$. The localization sequence therefore reduces the two vanishings to count three at excess $4T+3$ in the Laurent quotient. Use the [normalized differential](mixed-normal.md). After extracting $x$ the middle count is two, the excess $4T+6$ and the scaling $5T+3+2p$ at pole $p$.

Use $i=-1,0,1$ for the incoming, middle and outgoing spaces. The coefficients have $2+i$ distinct exterior letters $c_{u,v}\ne x$ and $L$ commuting letters $b_{j,r}\ne A$. At $p>1$ there is no $b_{0,3}$. Each letter then satisfies $S-2e\le0$, by the [weight table](mixed-support.md). Hence
$$
       5T+3+2p\le 2(4T+6-i),\qquad 2p\le 3T+11.
$$
The same pole bound holds at $p=1$. From $3e/2-S$ and $S-e$ respectively,
$$
\begin{aligned}
 L-p
 &=\sum_{\mathrm{commuting\ factors}}j
  +\sum_{\mathrm{exterior\ factors}}(u+v)-\frac{T+17+4i}{2},\\
 \sum_{\mathrm{commuting\ factors}} r
 &= T-7+2p-i+\sum_{\mathrm{exterior\ factors}}u .
\end{aligned}
$$
Each $u+v\ge3$ and $j+r\ge3$. The first inequality bounds $L-p$ from below, the second bounds $3L$ by the sum of $j+r$. Combining the identities gives
$$
       -\frac{T+5}{2}+i\le L-p,\qquad
       2(L-p)\le \frac{3T+3}{2}+i-p .
$$
Thus the signed intervals $[-8,6],[-8,7]$ and poles through $16,19$ suffice. Negative excess occurs only for $c_{3,0}$ with excess $-1$. No individual letter costs more than $4T+8$. Auxiliary substitutions only decrease the pole and never decrease the signed degree.

The [two maps](mixed-four.sh) give the following [ranks modulo $1009$](mixed-four.log).

| $T$ | Incoming space | Middle | Outgoing space | Incoming rank at least | Outgoing rank at least |
|---:|---:|---:|---:|---:|---:|
| 7 | 20395 | 45768 | 45925 | $15702+1230$ | $27341+1495$ |
| 9 | 105954 | 268547 | 318738 | $85366+4283$ | $172949+5949$ |

The sums are $16932+28836=45768$ and $89649+178898=268547$. All moment and pole denominators here are units modulo $1009$. Since the rational maps compose to zero these lower bounds prove both vanishings in characteristic zero.

Return to (2), now using $A,B$ for the two lower scalar cochains. A subscript on a cochain denotes exterior count. Choose $D_0 e=A_4$ and subtract the full differential of $e$. The first term begins at eight. The second is $B'=B-D_1e$ and $D_0 B'=-D_1(A-A_4)$, so $B'_4$ is closed. Choose $D_0 f=B'_4$ and subtract the full differential of $tf$. The projected residual changes by
$$
       -D_1^2e-D_2D_0e-D_1D_0f=D_0(D_2e+D_1 f).
$$
Both remaining inputs start at eight and both variations increase the count. This removes the physical count-five class in frame degree five.

## Restriction at seventh order

The [global projection and the higher counts](mixed-frame-image.md) left only the pairs of frame degree and exterior count $(5,5),(7,3),(7,7),(9,5)$. The [degree-nine insertion](frame-insertion.md) removes the last, and the preceding two calculations remove the other three for the same bulk solution. By the [injection into the regular frame](mixed-gluing.md#gluing-and-the-relative-image),
$$
          [R_7]\big|_{\operatorname{rank}(F_1)\ge4}=0
$$
with support at $F_0=0$. The invertible three-space pencils are disjoint from the map-rank-four locus inside the integrable support. Their [two physical pairings](origin/physical-pencil.md) vanish for the same choice. On the union of these two opens the supported group splits, since the [contraction](mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit) removes the nonintegrable intersection. The support sequence places the remaining obstruction over pencils of map rank at most three outside the invertible three-space locus, including $F_1=0$.

These are tests on restrictions of a fixed physical residual. None of the local primitives used to compute a restriction needs to be added to the global bulk interaction.
