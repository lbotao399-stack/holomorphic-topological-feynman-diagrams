# Support of the absolute higher obstructions

Use the [calibrated equations](../uniform.md). At order $k\ge7$ put $T=2k-3$, and use ordinary absolute degree $d=T+12$ and principal weight $5T$. Write $f=F_0$ and $A=F_1$ for the constant and linear Taylor terms of the closed two-form. The test is on the full cochain complex of $E(5|10)$, including the linear vector fields.

The [puncture comparison](puncture.md) gives
$$
 H^{d}_{f=0}(E(5|10))_{5T}\xrightarrow{\ \cong\ }
 H^{d}(E(5|10))_{5T},
 \qquad d\ge23 .
$$
Indeed the complementary groups vanish in degrees $d-1,d$. In the supported complex, ordinary cochain degree includes the shift by ten on the all-negative Laurent row. No regularity of an individual primitive at the puncture is presumed.

For positive $T$ the [planar frame theorem](frame.md) improves the upper degree bound on the puncture to nineteen. It also applies at the [first possible odd auxiliary power](../odd/). The [positive-jet comparison](positive.md) identifies the absolute test at every $T\ge5$ in degrees $d\ge13$ with a quotient on differentiated vectors and field strengths. It keeps the linear vector fields. The two comparisons were obtained independently by `mt_scale_review` and `mt_orbit_review`, respectively.

## Restriction in the first Taylor coefficient

For a closed subset $Z$ of the affine space of $A$, take the augmented localization complex in a finite homogeneous set of equations defining $Z$, in addition to support at $f=0$. Denote the cohomology by $H^\bullet_{f=0,A\in Z}$. The differential acts on the localizations by the quotient rule. Even when it differentiates coefficients, the restriction maps commute with it. The exact sequence of supports gives
$$
 \begin{aligned}
 H^{d-1}_{f=0}(A\notin Z)_{5T}&\longrightarrow
 H^d_{f=0,A\in Z}(E(5|10))_{5T}\\
 &\longrightarrow H^d_{f=0}(E(5|10))_{5T}
 \longrightarrow H^d_{f=0}(A\notin Z)_{5T}.
 \end{aligned}
$$
Here the outside groups use derived sections over the indicated open. The same sequence applies on successive open complements. To prove that the middle arrow is onto requires vanishing only on the right. Proving injectivity also requires the image of the leftmost arrow to vanish.

First take $Z$ to be the union of the locus of map rank at most three and the common-factor locus with transverse rank at most three, in the [pencil classification](../../curvature-coupling/fourth-order/pencils/#the-filtration). On the complement, only the nondegenerate transverse Hessian can contribute. For the filtration by Laurent excess plus missing translations, the preserving differential contains the equations $(A\wedge A)^\sharp/2$ on the quadratic vectors. Where one of these is a unit the positive bracket contracts by multiplication with the corresponding quadratic vector letter divided by its differential. The translation transport commutes with this contraction in the graded sense. The linear-field action can be taken after this calculation by filtering out the linear fields, or by the [affine resolution](../hessian-transgression.md#an-equivariant-model-on-the-open). The bounded excess filtration therefore discards the nonintegrable locus.

On the remaining orbit the [relative computation](../hessian.md) allows classes starting at $k=9$. The [absolute transgression](../hessian-transgression.md) removes the entire degree $d$ on this open. For a partition into $v$ distinct positive parts the surviving degrees after the quadratic curvature differential are
$$
 T+8+3v+5\epsilon_5+7\epsilon_7+9\epsilon_9 ,
 \qquad v\ \text{odd},\quad \epsilon_i\in\{0,1\}.
$$
At $v=1$ the required additional degree is one, unavailable from $5,7,9$. At $v\ge3$ the least offset is seventeen. Thus the rightmost group vanishes. Every higher obstruction is an image from $f=0,\ A\in Z$. The preceding degree can occur at $v=1$, so no injectivity on this smaller support is claimed.

These two reductions concern the absolute obstruction class. They give no choice of counterterm on the excluded strata. In particular they do not solve the [seventh-order equation](../filtered.md#the-seventh-order-class).
