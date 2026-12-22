# Fourth-order quantization at the flat vacuum

Let $I$ be the classical action in the [potential formulation](../curvature-coupling/density.md) on $\mathbb R\times\mathbb C^5$. Use the calibrated coefficients
$$
 u=\hbar^2,\qquad \lambda^3=\frac{gu}{14\,155\,776\pi^{10}} ,
$$
where $g$ multiplies the classical three-potential vertex. Use the [five-field curvature correction](../curvature-coupling/) $J$, the seven-field correction $K$ and the nine-field correction $B$ of the [third-order solution](../curvature-coupling/third-order/comparison.md), with their formal density lifts. Choose their [simultaneous strict representatives](../curvature-coupling/fourth-order/STRONG.md).

There is an eleven-field local correction $C$, with the density included to arbitrary arity, for which
$$
 \boxed{\quad I+\lambda J+\lambda^2K-uB-\lambda u C\quad}
$$
solves the local quantum master equation through curvature order four. The grading gives $\lambda$ order one and $u$ order three. This is a construction by finite linear splittings at each arity. It preserves the flat vacuum and is polynomial at vanishing field strength. The result does not require, or imply, that the entire degree-seventeen obstruction group vanishes.

## Seven fields of form type

Set $g=1$ during the auxiliary calculation. The [one-wall induction](wall/heat.md#solving-the-equations-in-the-order-detected-at-the-wall) through determinant order five and the [full sixth-order colour calculation](wall/seven.md#completing-determinant-order-six) give both local equations. At determinant order seven use the [seven root factors](wall/seven.md). The last step requires only the bulk equation with one, three and five vectors at that determinant order.

To compare the two filtrations, use $m$ for the power of the wall coefficient $t$, $w$ for the form count and $h$ for the vector count. A bulk interaction has $h+w=m+3$. A bulk defect has $h+w=m+4$. Both have determinant order $n=(m+w-1)/2$. At $n=7$ the three newly solved equations are
$$
\begin{array}{c|rrr}
 h\ \text{in the defect} &1&3&5\\
 w&9&8&7\\
 m&6&7&8
\end{array}.
$$
Use the truncation through $n=7$ and $m=8$ simultaneously. This is closed under the comparison and changes of representative in [the branch argument](wall/branch.md#changing-the-representative), since all input powers are nonnegative, tree contractions add both indices and a bulk loop adds one and three respectively. Both classical cubics have $m=0$. The one with three potentials has $n=1$.

The [comparison of the first six powers](wall/branch.md#the-first-six-powers) now applies to the actual complete differences through $m=6$. Indeed $w\le m+3$ gives $n\le m+1$. Thus the odd powers one, three and five can be removed and the even powers two, four and six matched to $\lambda J,\lambda^2K,-uB$. The changes are performed on the bulk after the wall test. The same coefficients occur throughout. Power seven has no effect on power eight since it would require a nonzero power-one partner. There is no extra higher-loop term at $m=8$.

Use $d_0$ for the vector part of the strict tree differential and $d_2$ for the substitution of $(F\wedge F)^\sharp/2$ for a vector, where $F=\partial\gamma$ is the holomorphic field strength and $\sharp$ uses the prescribed volume. Write $\mathcal O_2$ for the unrooted two-loop contact. Divide the power-eight correction by the scalar coefficient of $-\lambda u$ at that power. With $C_w$ its components and
$$
 R_4=\mathcal O'_2(I)J-\{J,B\}
       +\frac{1}{28\,311\,552\pi^{10}}\{K,K\},
$$
the four equations just obtained are
$$
 \begin{aligned}
 d_0 C_1 &= (R_4)_1, &
 d_0 C_3 &= (R_4)_3-d_2 C_1,\\
 d_0 C_5 &= (R_4)_5-d_2 C_3, &
 d_0 C_7 &= (R_4)_7-d_2 C_5 .
 \end{aligned}
$$
In particular no zero-momentum specialization or suppression of transverse jets has entered. These are ordinary polynomial equations as well, by [the filtered translation comparison](wall/branch.md#translation-comparison-at-fixed-count). The [affine criterion](../curvature-coupling/fourth-order/affine/) solves the remaining equations at $w=9,11$ and gives exactness in the ordinary absolute complex. The closedness used there is the [polarized contact identity](../curvature-coupling/fourth-order/#the-fourth-coefficient).

## Simultaneous Ward conditions

The strict residual is in the relative integrated complex with two derivatives on each vector $X$, one derivative on each $F$ after extraction, and all ten constant-form actions zero. For the loop term use the [linear insertion calculation](../curvature-coupling/fourth-order/subdivision.md), the [constant two-form calculation](../curvature-coupling/fourth-order/#the-ten-constant-two-form-actions) and the [simultaneous jet comparison](../curvature-coupling/fourth-order/STRONG.md#application-to-the-primitive). Brackets of the positive corrections preserve the same tests on each uncontracted letter.

At principal weight 25 the [degree-seventeen relative-to-absolute map](../curvature-coupling/fourth-order/#relative-and-absolute-obstructions) is injective. The possible quadratic-curvature source has zero degree-thirteen coefficient by the [eight-input calculation](../curvature-coupling/fourth-order/eight/). Thus the class of this residual also vanishes relatively. By [the relative comparison](../curvature-coupling/fourth-order/STRONG.md) we may choose **one** eleven-input primitive with all these conditions. This last step can change the individual components of the primitive. It preserves the specified residual.

Restore $g$ on the component with $w$ forms by $g^{1+(w-1)/2}$. This is exactly the [coupling rule](../curvature-coupling/fourth-order/#orders-and-the-remaining-group) with one factor of $u$. The part of the differential increasing $w$ by two introduces one $g$. The constant-form actions are homogeneous by the same rule. Explicitly for each constant two-form $f$ the action sends
$$
 X\longmapsto g(f\wedge F)^\sharp,\qquad F\longmapsto-\partial\iota_X f .
$$
Consequently the strict primitive is regular at $g=0$ as well. Its data, counting derivatives on potentials before extraction, are
$$
\begin{array}{c|rrrrrr}
 w &1&3&5&7&9&11\\
 \text{vector count}&10&8&6&4&2&0\\
 \text{power of }g&1&2&3&4&5&6\\
 \text{holomorphic derivatives}&29&30&31&32&33&34\\
 \text{determinant order}&4&5&6&7&8&9
\end{array}.
$$

## Lift to the full potential theory

Use $\rho=1-\nu$, $X=\mu/\rho$ for the density and unconstrained vector. The tree differential $Q_g=\{I,-\}$ on these variables and $F$ reads
$$
 Q_g\rho=-D_a(\rho X^a),\qquad
 Q_g X^a=-X^b D_b X^a+\frac{g}{2\rho}(F\wedge F)^{\sharp a},
 \qquad Q_gF=-\mathcal L_XF .
$$
Here $a,b$ are tangent slots and $D_a$ is total differentiation. The exact part of $Q_g\gamma$ drops out. Use the same expression for $R_4$ on the full fields, now with $g$ in the numerator of the last term. The local Bianchi identity on the full fields gives $Q_g R_4=0$ since all lower equations hold. Its projection is the strict residual.

In detail, the [two-letter vertex argument](../curvature-coupling/fourth-order/#strict-reduction-and-translations) excludes an internal scalar-potential vertex $\beta\,\mathrm{div}\,\mu$ from the two-loop contact. Transferring the divergence to a potential derivative gives zero by exact-shift invariance, also with the insertion of $J$. All density legs are therefore external. In the remaining bivalent classical vector vertex a surviving vector is exactly $X$. Its zero-momentum integral vanishes by heat composition. At the classical three-potential vertex the second variation leaves $F$. The higher vertices retain the indicated positive vector jets and field strengths by the [scalar-free lift](../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential). A divergence at any input vanishes on the strict projection or transfers to the same gradient identity on an internal edge. These arguments also apply to the tree brackets of the corrections. Thus the full residual belongs to the complex of densities, differentiated vectors and closed field strengths modulo total derivatives.

Extend the strict $C$ in these variables and put $e=Q_g C-R_4$. It is in the kernel of setting $\nu=\mathrm{div}\,X=0$ with all their derivatives. At its least field number the differential is $\nu\mapsto D_a X^a$, zero on the other letters. In a polarized density slot this is multiplication by the momentum covector. It is injective, and its cokernel is the positive transverse vector module. In arities at least five the [translation resolution](../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential) proves the same statement on tensor products of these slots and closed forms after integration. In particular the restriction kernel has zero cohomology for this linear differential. The first possible error has twelve fields. At each successive least arity subtract a kernel primitive of that part of $e$. Every nonlinear variation raises arity. This gives a coefficientwise formal local solution of
$$
 Q_g C=\mathcal O'_2(I)J-\{J,B\}
       +\frac{g}{28\,311\,552\pi^{10}}\{K,K\}.
$$
The linear primitive trades one vector for one density and removes one derivative. The nonlinear variations preserve the table for $C$ when vector count excludes density fields and derivative count includes differentiation on them. Indeed transport adds one vector and one derivative, and the quadratic form insertion trades one vector for two potentials and adds two derivatives. Correction of the error then removes one vector and one derivative. All powers in the table stay nonnegative. The scalar potential is unrestricted, and the corrections are independent of it and invariant under exact shifts of $\gamma$. No linear source is generated.

## Effective interactions

Here and in [the scale comparison](scales.md) give $\lambda,\hbar$ integer degrees two and three. The local solution has zero defect through degree eight. Degree nine would require an odd loop count with these inputs and vanishes by real reflection. The scale construction, including the full free differential, therefore gives the renormalized master equation and scale composition modulo degrees at least ten at every positive scale, on arbitrary compactly supported fields. The [coherent residual action](residual.md) applies through this same degree. This assertion is in the calibrated ring. It makes no extension of the action in integral powers of $\hbar$ alone at fixed nonzero $g$.

The next local equation occurs in degree ten and is solved by the [fifth-order construction](fifth.md). In the coefficient of $\lambda^2 u$ the known residual is
$$
 \mathcal O'_2(I)K+\tfrac12\mathcal O''_2(I)(J,J)
           -\{J,C\}-\{K,B\}.
$$
The two marked insertions have the factor $1/2$ because the contact is the unrooted polarized contact. The [grading replay](fourth.py) checks this coefficient, the lower signs, the field counts and the kernel and cokernel tests.
