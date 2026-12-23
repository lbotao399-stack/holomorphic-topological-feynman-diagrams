# Linear frame insertions in the actual order-seven equation

Take the [calibrated branch](uniform.md) at $g=1$, keeping the displayed powers of $\lambda,u$ outside the coefficients. Write $Q=\{I,-\}$ for the classical strict differential. Use $I_5,I_6$ for the coefficients of $\lambda^2u,u^2$, and $R_7$ for the coefficient of $\lambda u^2$ in the defect before inserting the seventh correction. We can choose the solution through six so that the ordinary degree-nine frame component of the class of $R_7$ is zero. In particular the [global image on the map-rank-four open](mixed-frame-image.md) has no component in frame degree nine for this solution. Below we derive the remaining frame equations as well.

## One choice at order four

Take the [solution through six](sixth.md). Its $C$ in the term $-\lambda u C$ need initially have only one derivative per vector. Subtract the [relative fourth-order primitive](fourth.md#simultaneous-ward-conditions). The difference is closed with eleven inputs at integrated weight $35$, hence represents a class in $H^{16}(E(5|10))_{25}$ by the [translation theorem](../curvature-coupling/third-order/constant-forms/tower/translation.md).

In the [linear-field filtration](../curvature-coupling/fourth-order/README.md#relative-and-absolute-obstructions) all relative groups through degree thirteen at weight $25$ vanish, including the [seven-](../curvature-coupling/fourth-order/SEVEN.md) and [eight-input tests](../curvature-coupling/fourth-order/eight/). Any positive scalar linear-field degree is at least three, so in total degree sixteen the only possible contribution has linear degree zero. Its edge map is surjective. By [the relative comparison](../curvature-coupling/fourth-order/STRONG.md), using the very same projection to five translations, one may therefore represent the difference by an integrated cocycle with vector orders at least two, form orders at least one and all ten Ward identities. Add this representative to the relative primitive. The remaining change of $C$ is $Q$-exact in the differentiated vector complex. Use the [generator flow](wall/branch.md#changing-the-representative) with this change at order four, **retaining** the induced corrections at five and six. If needed use the [successive Ward matching](uniform.md#a-common-tower-of-representatives) starting at five, leaving the new $C$ fixed.

Thus $J,K,B,C$ meet the relative insertion conditions. For the five-input $J$ these conditions on a varied vertex are the [Euler derivative conditions](../curvature-coupling/fourth-order/subdivision.md#splitting-the-schwinger-time). No such conditions on linear vector insertion are assumed on $I_5,I_6$.

## Projection to a group degree

Let $G=SL_5$ with moving frame $g_0\in G$, and $Z$ a spatial position. Use the ordinary frame change
$$
 X(Z)\longmapsto g_0X(g_0^{-1}Z)+ d g_0\,g_0^{-1} Z,\qquad
 F\longmapsto (g_0^{-1})^* F.
$$
Here $d$ differentiates along the group. This intertwines the absolute jet differential with the sum of the jet and de Rham differentials, by the [moving frame identity](origin/puncture.md#a-global-moving-frame-calculation). Order the group differentials on the **right** of the jet coefficient. On invariant symbols this is just addition of $g_0^{-1} d g_0$ to the linear vector slot $X_1$.

The same operation is defined on invariant integrated symbols with differentiated vectors. Indeed on the positive vector jets the shift is constant in space and commutes with total derivatives, including on the primitives of integrations by parts. The omitted zeroth vector at the spatial origin transforms linearly and its common transport term integrates to zero by the divergence condition. More explicitly, before setting $X_0=0$, differentiating the fields gives the same absolute jet identity as above. The part containing $X_0$ acts by $-X_0$ times total differentiation on the other jets and is discarded on both sides. The top coefficient of the five translation variables is unchanged under transport of their volume, since $\det g_0=1$. Hence the frame map commutes with the five-translation projection, with the common degree sign if using the signed chain convention there.

For $h=3,5,7,9$ let $\Delta_h$ take the group-degree-$h$ coefficient by an invariant linear functional on the group forms which kills exact forms and evaluates to one on the chosen primitive. Such functionals exist on the left invariant exterior complex by scalar cohomology and averaging over the compact real form for the right action. In these degrees the group cohomology is one dimensional. The construction is a chain operation even on inputs which are not closed. Indeed the de Rham term evaluates to zero and $Q$ acts on the left coefficient. Invariance gives an invariant output. On closed inputs it is the corresponding component of the ordinary group coaction.

When applying this operation to the bracket with a fixed lower interaction on the left, one first varies the vertices, using the Euler derivatives. The frame substitution commutes with spatial derivatives and with variations of the positive variables, as the shift is independent of the fields. The invariant pairing is fixed. A lower varied vertex with the relative conditions has no positive frame coefficient. Thus for $J,K$ on the left and an integrated correction $W$ on the right,
$$
 \Delta_h\{J,W\}=\{J,\Delta_h W\},\qquad
 \Delta_h\{K,W\}=\{K,\Delta_h W\}.
$$
The same assertion applies to the other relative corrections. For a positive-loop contact through the indicated residual all correction vertices have order at most four. The [subdivision cancellation](../curvature-coupling/fourth-order/subdivision.md) kills a linear insertion on a classical vector in the full contact, and the relative corrections themselves have zero linear insertion on their uncontracted legs. Equivalently the integrated contact is independent of the frame shift. This uses the sum over edge placements.

Apply the operation to the [fifth equation](fifth.md#the-first-two-marked-vertices), the [sixth equation](sixth.md) and the [nine terms of the seventh residual](filtered.md#the-seventh-order-class). All positive-loop terms drop out. The only surviving terms satisfy
$$
 \begin{aligned}
 Q\Delta_h I_5&=0,\\
 Q\Delta_h I_6&=-\frac{\{J,\Delta_h I_5\}}{14\,155\,776\pi^{10}},\\
 \Delta_h R_7&=\{J,\Delta_h I_6\}+
               \frac{\{K,\Delta_h I_5\}}{14\,155\,776\pi^{10}} .
 \end{aligned}                                                     \tag{1}
$$
The denominators are exactly those in the calibrated equations. The three integrated lengths are $13-h,15-h,18-h$ at weights $45,55,65$. These equations concern a single set of representatives. There is no use of the vanishing of an independently chosen local primitive of $I_5$ or $I_6$.

## Four and six inputs

At $h=9$ the first term $\Delta_9 I_5$ vanishes already before integration on invariant densities. Let $w$ count form slots. The four inputs have $w=1,3$. At integrated weight $45$ the excess of covariant over contravariant indices requires determinant exponent $(9+w)/2$. There are at most four momentum covectors. Scale one direction in their common annihilator by a nonzero scalar. In the polarization $F_i=p_i\wedge\alpha_i$ the one-form polarizations can supply pole order at most $w$, the vectors supply none. Since $(9+w)/2>w$, every term vanishes.

At integrated weight $5(T+2)$ for $T=7,9$ there is no nonzero closed invariant six-input symbol with differentiated vectors and $w$ odd. Here is a direct proof, so the short length does not require an extension of the large-arity translation theorem.

Use the [momentum lemma](../curvature-coupling/third-order/uniqueness/README.md#a-momentum-vanishing-lemma) at six inputs. Truncating vectors to order at least one has the same lower depth bound of one as truncating at two, since the removed module has finite length. Removing any slot leaves five independent momentum blocks of combined depth at least five. The balanced symbols inject into the quotient with untruncated vectors and free one-form coefficients by the same exact sequences. Eliminate a free form momentum, available since $w$ is odd. Transverse waves with all fused bases invertible therefore detect the input. In its lowest nonzero $w$, closure requires that the differential by vector commutators and Lie derivatives on forms vanish. On conserving waves these are the full pair substitutions of [the six-input computation](../curvature-coupling/third-order/uniqueness/six.md#seven-wave-test). Only the common constant-vector transport has been discarded, and it is zero after conservation. There is no linear-vector subtraction here.

The determinant exponent after removing the translation volume is $(T+2+w)/2$. In the [rank replay](frame-insertion.py) multiply each fused determinant factor at weight fifteen by the power $(T-3)/2$ of that **same fused determinant**, and multiply the orbit character by the same power of the permutation sign. For the linear algebra the tests over the prime $1009$ lift as in the six-input calculation. Each entry is the rank and also the full dimension of the signed upper tensor space.

| $T$ | $w=1$ | $w=3$ | $w=5$ |
|---:|---:|---:|---:|
| 7 | 39 | 116 | 29 |
| 9 | 29 | 116 | 39 |
| 13 | 29 | 116 | 39 |

The last row is included for the lower ordinary groups at order eight. These injective tests on each lowest form count prove the assertion. Applied to (1) they give
$$
 \Delta_7 I_5=0,\qquad \Delta_9 I_5=0,\qquad
 \Delta_9 I_6=0,\qquad \Delta_9 R_7=0 .
$$
The remaining degree-seven test reduces to $\{J,\Delta_7 I_6\}$ with $Q\Delta_7 I_6=0$.

## Passage back to support

The degree-nine coefficient of the ordinary obstruction has degree $23-9=14$ at weight $55$. Its five-translation projection has length nine, so the translation theorem applies both before and after the frame operation. It is zero by the last equation. The preceding puncture degree thirteen is absent from $-2,5,7,14$ by the [absolute planar calculation](mixed-frame-image.md#the-order-of-restriction), so the supported coefficient injects into this zero image. The naturality of forgetting support and [the intrinsic projection](mixed-frame-image.md#an-intrinsic-projection) now remove frame degree nine on the map-rank-four open. This last conclusion uses the **physical** residual with the common lower choice above.

Run `python3 -IB frame-insertion.py | cmp - frame-insertion.log` for the [signed orbit ranks and lengths](frame-insertion.log).
