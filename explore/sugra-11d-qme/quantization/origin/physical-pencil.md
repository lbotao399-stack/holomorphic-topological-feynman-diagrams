# The actual seventh-order residual on the invertible pencils

Keep the common lower solution of [the frame insertion calculation](../frame-insertion.md), at unit cubic coupling. **Both exceptional scalar tests of the physical $R_7$ are zero.** Thus its image on the full invertible three-space pencil stratum is zero, by the [two-scalar bound](doubles.md) and [the two normal cycles](two-cycles.md). The local classes on this stratum remain nonzero. The argument uses the two previous physical equations and makes no assertion that an arbitrary class in $H^{23}_{f=0}(E(5|10))_{55}$ has zero image.

## Transferring the previous two equations

Write $V_J,V_K$ for the evolutionary derivations on jets induced by the Hamiltonians $J,K$. On $X$ use variation in the one-form potential, on $F$ the exterior derivative of the variation in $X$, with the [strict bracket conventions](../filtered.md#the-linear-equations). Prolong by total derivatives. These are well-defined on divergence-free $X$ and closed $F$. Gauge invariance of the potential variation gives zero divergence, and taking the exterior derivative kills the gradient ambiguity of the vector variation. Equivalently on the two constrained jet spaces the Hamiltonian operator is the constant off-diagonal operator given by exterior differentiation with the volume identification and the graded bracket signs. The Hamiltonian derivation of $I$ is $Q$. Jacobi and the [equations for $J,K$](../../curvature-coupling/fourth-order/#the-fourth-coefficient) give
$$
      QV_J+V_J Q=0,\qquad QV_K+V_KQ=-V_J^2.               \tag{1}
$$
These are identities on jets. A total derivative has zero variational derivative. Neither prolongation contains an undifferentiated $X$, by the conditions on **varied** vertices in the [linear insertion argument](../../curvature-coupling/fourth-order/subdivision.md). Thus on the five-translation projection each induces its integrated bracket. In fact no lower translation count can contribute, and applying a derivation to a translation removes that translation. The sign of passing the five odd factors is offset by the degree orientation of [the translation comparison](../../curvature-coupling/third-order/constant-forms/tower/translation.md#1-five-translations-on-chains), since the two degree shifts are three and five.

All three derivations extend to localizations by the quotient rule, with the same cover-degree sign in the total complex. Thus (1) holds with support. Forgetting some support commutes with the derivations on the augmented complexes. Equivalently, on the all-negative Laurent row each derivation acts by its quotient rule followed by projection. On discarding a support coordinate use the [finite lift](../zero-first/origin.md#the-connecting-map-on-representatives) on the entire system, or apply the projection of augmented complexes first. In particular, separate applications of a chosen Laurent contracting homotopy need not commute with $V_J$.

Use $\Delta_3$ with the group factors at the right as in [the integrated equations](../frame-insertion.md#projection-to-a-group-degree). With the signed translation projection a drop of three in the length multiplies each of the three projected coefficients by the same orientation sign. Choose the common sign on the two lifts to agree with that projection of the residual. Absorb the scalar $1/(14\,155\,776\pi^{10})$ into $\Delta_3 I_5$. We can use cochains $A,B$ with support in $f=0$ of degrees and principal weights $(15,35),(17,45)$ satisfying
$$
 QA=0,\qquad QB=-V_J A,\qquad
           [\Delta_3 R_7]=[V_J B+V_K A].                         \tag{2}
$$
Here $B$ is just a lift of the sixth-order frame component, distinct from the third-order Hamiltonian.

To check the lift, both maps from support to ordinary cochains and from ordinary cochains to integrated symbols commute with these operations. The needed cohomology maps are isomorphisms. For the former the [puncture formula](frame.md) and [planar ranks](../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation) give

| Principal weight | Possible puncture degrees | Degrees compared |
|---:|---|---|
| 35 | $2,9,11,18$ | 15 |
| 45 | none | 17, 18 |
| 55 | $-2,5,7,14$ | 20, 23 |

For the latter the integrated lengths are at least ten. Explicitly, lift the class of the first term. The degree-eighteen comparison gives a primitive of the required second equation. If the first image is the prescribed first cochain minus $Qe$, take the prescribed second cochain minus $V_J e$ to accompany it. The residual then changes by $Q V_K e$. The second images now differ by a cocycle, correctable by the degree-seventeen comparison. By (1) the residual class is unaffected by these exact changes. This proves (2), using naturality of the frame operation before and after forgetting support. This lifting argument works one map at a time.

Fix either exceptional semisimple $M_0$ of [the normal chains](two-cycles.md#the-normal-chains). Forget all support except in the three normal constants $v$. Complete at the point with $X=0$, $F=\iota_{M_0 y}\nu_3$. This is only a test at the specified point with its formal parameters retained. It suffices because the two tests already detect the image on the whole open. The regular derivations are continuous for completion, even when a derivative lowers the order in the maximal ideal by one. We prove below that $A=Qe$ here. Then
$$
          B'=B-V_J e,\qquad QB'=0,\qquad
          V_J B+V_K A=V_J B'-Q V_K e .                            \tag{3}
$$
It remains to understand a **single** first-order derivation on a local closed class. No claim of closure or extension for $B'$ on the global jet space is needed.

## A fixed slice with only three supports

At $N=3$ use the diagonal determinant-one spectral curve completed at $M_0$, and take $\mathfrak k'$ to be the line of $\operatorname{diag}(1,0,-1)$. At $N=2$ use all three traceless entries of $Z$ on the [block chart](doubles.md#a-chart-through-the-double-root), completed at $Z=0$, with $\mathfrak k'=\mathfrak{sl}_2$ on the first and third coordinates. In both cases denote the varying matrix by $M$, the odd linear ghost of $\mathfrak k'$ by $z$, the independent physical planar Hamiltonian field by $x$, and the normal series in the [lifted modes](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) by $U,\Xi$, odd and even respectively. Define the restriction $p$ by
$$
 X=\big(\tau+zy+U(y+s),\ x\big),\qquad
 F=\iota_{M(y+s)+\Xi(y+s)}\nu_3 .
$$
In the second formula $M(y+s)$ denotes matrix multiplication. Use
$$
 \begin{aligned}
 Dz&=z^2, &DM&=[z,M], &Ds&=zs-\tau, &D\tau&=z\tau,\\
 DU&=-[zy,U]-[U,U]/2, &&
 D\Xi=-[zy,\Xi]-[U,My+\Xi], &&Dx=-[x,x]/2 .
 \end{aligned}                                                    \tag{4}
$$
Here the commutator of matrices has its usual sign, while the brackets with vector fields are spatial Lie brackets. Direct substitution gives $Dp=pQ$. For example, the derivative of the shift in $U$ contributes $(zs-\tau)\cdot\partial U$, cancelling the $zs$ in the translated linear action. The three support coordinates become $M s+\Xi(s)$, equivalent formally to $s$.

The map $p$ is a surjection on completed regular coordinate algebras and a comparison with the indicated three supports. We detail why it also permits a calculation of the induced derivation.

1. At the first linear step use the comparison of [all jets](generic.md#comparison-with-all-jets), with the [resonant representatives](resonances.md#a-normal-lie-algebra-on-a-spectral-chart). Here the linearization is at the specified **semisimple** point. The transverse first jets pair with twenty-six quadratic-vector directions. The orbit directions in the first jet pair with the linear ghosts moving the pencil. The remaining infinitesimal parameters are precisely the normalized diagonal parameter or the three traceless block entries. Indeed the stabilizer has six shears, the three planar linear generators and a normal factor of dimension two or four. Its orbit has dimension thirteen or eleven. In the fourteen-dimensional tangent space of integrable pencils this leaves one or three parameters.
2. The six mixed constants and the plane constant are now ordinary. Their linear pairs remove the six shear ghosts and the normal linear ghost in direction $M_0$. The remaining normal linear directions are exactly $\mathfrak k'$. The other survivors are the planar fields, the higher normal modes in (4), and the three supported normal pairs, kept on both sides. Thus on the regular coordinate generators the linear map is onto with acyclic kernel. This formulation retains the planar linear ghosts, and uses no residual normal degree-one class for the direction $M_0$.
3. Lift the linear paired generators to pairs $r_i,Qr_i$ generating the kernel, correcting the first members to have zero image under $p$. For precision, lift a basis of the target generators by their linear preimages and invert the resulting substitution with identity linear term by successive orders. This gives surjectivity and permits the corrections just stated. The kernel pairs together with these lifts form formal coordinates, by the same inversion. Every jet has finite linear decompositions and each coefficient to fixed order of an individual substitution uses finitely many jets. These constructions work in the completion by count of deviations at the point.
4. For support, use $v,Qv$ as literal lifts of their images, which are also coordinates on the target by invertibility of $M_0$. They form three exact pairs on both sides. On the Laurent row the linear comparison therefore cancels the regular kernel pairs without touching the poles. To see convergence, count all coordinates with signed count on the Laurent powers. The linear step preserves count, contraction of the regular pairs preserves count and pole order, and the nonlinear terms raise count. No nonlinear term differentiates $v$ in these coordinates. The linear $Qv$ transport can increase pole order, but only the regular-pair contraction is needed on the kernel, since it supercommutes with this transport. On terms of positive kernel-pair count it sends $Qr_i$ to $r_i$ and divides by that count. Each successive correction in the kernel therefore uses bounded poles and converges in the formal numerator. This proves the comparison with support.

In (4) the supported shift pairs reduce to their top residue $\tau^1\tau^2\tau^3/(s^1s^2s^3)$ with support shifts. Indeed the Euler contraction sending $\tau$ to $-s$ commutes in the graded sense with the linear action. Its anticommutator with $D$ is the signed shift count. Count zero consists only of that residue, invariant in the Laurent quotient. The remaining $z$ differential computes ordinary linear Lie algebra cohomology with coefficients in the other normal modes and parameters. It leaves their invariant complex times scalar degree $a=0,1$ for the line or $a=0,3$ for $\mathfrak{sl}_2$. This follows by taking the weight-zero part for the line and the trivial isotypic part for $\mathfrak{sl}_2$. On the other isotypic parts the linear cohomology is zero. One may work order by order in the spectral parameters, since the linear action preserves parameter degree and all other terms preserve or raise it. Equivalently the linear contraction on the nontrivial isotypic parts commutes in the graded sense with the equivariant remaining differential.

## Which fixed-slice degrees can occur?

Use the block scaling of [the moving calculation](toric.md), of spatial weights two on the three normal coordinates and three on the plane. A global class of principal weight $5T$ has this character $6T$, by the determinant-one torus action. The lift in (2) may be taken in this character. On the global Laurent row the linear torus acts by coordinate weights. In an augmented complex one may use its eigenbasis for the supports. In the completion $M$ has block weight zero and excess zero, where excess means principal weight minus ordinary degree. All the restrictions and the paired-coordinate comparisons preserve both gradings. The operators $V_J,V_K$ increase block weight by twelve and twenty-four, and excess by seven and fifteen, respectively, by their principal and degree shifts and special-linear equivariance. Consequently $B'$ in (3) has the same two gradings as $B$, choosing the primitive in its indicated component. Projection onto the component is valid in the completion order by order.

Count the exterior $U$ letters by $h$, and set $2R$ equal to the sum of $i+j-2$ on the lifted normal modes of both parities. On invariants, $\sum(i-j)=0$ by the diagonal linear generator in $\mathfrak k'$. Thus $R$ is integral and the sum of Taylor order minus one on the normal modes is $3R$. For $A$ and $B'$ the original degree is $T+8$. After the three residues the planar weight $w$ and degree $n$ obey
$$
                   w=2(T-R),\qquad n=2+2R-a-h .                 \tag{5}
$$
Indeed $6R+3w=6T$, and the excess identity is
$$
                    -6-a+6R-h+2w-n=4T-8.
$$
The two planar translations give $R\le T+1$. Each exterior normal letter requires a distinct lifted mode. These bounds also show finiteness in each test after removing the supported pairs, apart from formal coefficients in $M$.

Use the [relative planar ranks](toric.log) and [weight eighteen](../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation). For positive weights through eighteen the only relative degrees are seven at weight eight and nine at weight fourteen. At zero and minus two take the relative upper bounds $\{0,4\}$ and $\{2\}$. Allow also every degree three higher for the absolute planar algebra. The [degree check](physical-pencil.log) gives the complete upper list

| $T$ | $N$ | $R$ | $n$ | $(h,a)$ |
|---:|---:|---:|---:|---|
| 7 | 2 | 3 | 7 | $(1,0)$ |
| 7 | 2 | 7 | 7 | $(6,3)$ |
| 7 | 3 | 3 | 7 | $(1,0),(0,1)$ |
| 9 | 2 | 5 | 7 | $(5,0),(2,3)$ |
| 9 | 2 | 5 | 10 | $(2,0)$ |
| 9 | 3 | 5 | 7 | $(5,0),(4,1)$ |
| 9 | 3 | 5 | 10 | $(2,0),(1,1)$ |

## The first term is locally exact

Here we use that $A$ comes from **global** support. Make the moving substitution with normal group $SL_3$ in place of the full group, with the entire normal parameter chart, keeping $b$ as an ordinary variable in the term $b\,dp\wedge dq$. This uses the [normal frame equations](generic.md#the-normalized-moving-family) with the [nonlinear bracket](resonances.md#a-normal-lie-algebra-on-a-spectral-chart) and the [block action](doubles.md#a-chart-through-the-double-root). The group acts only on the normal coordinates and preserves the three equations of support up to invertible change. After shift residue let $P$ denote the class at $b=0$. In the invariant complex it satisfies
$$
           \delta[P]=0,\qquad \delta U=\Xi,\quad\delta\Xi=0.       \tag{6}
$$
In fact the first $b$ equation gives $(\iota_M+\delta)[P]=0$. On group cohomology the contraction induces zero by the [linear insertion proof](toric.md#two-insertions-on-the-normal-vectors), using right invariant representatives. More explicitly the normal data and the right group action transform together under the normal stabilizer. Take right invariant group representatives before taking these simultaneous invariants, by reductivity. On a closed bi-invariant representative every constant matrix contraction is exact, with a primitive depending linearly and equivariantly on the matrix, by averaging. Substitution of $M$ is allowed since the coefficient differential fixes it. This proves (6), also after formal expansion. On invariants after taking group cohomology $\delta$ and the weighted contraction $H\Xi_{ij}=(i+j-2)U_{ij}$ are chain operations with
$$
                            H\delta+\delta H=2R .
$$
Here $U_{ij},\Xi_{ij}$ denote the coefficients of the lifted mode. The bracket and its linear commutator with $M$ give these identities as in [the positive-index calculation](resonances.md#positive-weights-and-the-plane-constant).

The residual $a$ components in (4) are detected by restricting this moving test to the connected subgroup with Lie algebra $\mathfrak k'$. To check this, move $z$ to the right Maurer–Cartan form $(dk)k^{-1}$ of that subgroup and transport the other fields and $M$ by $k$. This is exactly the substitution above restricted to $g=k$ at $b=0$. An invariant class of the other variables stays fixed, and the scalar linear classes map to the group exterior generators. This detects both columns of the fixed-slice cohomology described after (4). The degree-one column for $N=3$ is therefore zero since $H^1_{\rm dR}(SL_3)=0$.

For $R=7,h=6$ at $N=2$ the five quartics and one sextic already cost all fourteen units of normal weight. There is no $\Xi$ for $H$ to replace. For $R=3,h=1,a=0$ the [weight-nine scalar calculation](scalar-normal.md#what-the-scalar-test-removes) gives $H[P]=0$ on this component. The $a=0$ projection is just evaluation at group identity with group differentials zero. In both cases (6) and $H\delta+\delta H=2R$ now give zero. This proves that $A$ is exact in the fixed slice, hence in the completed supported ambient complex by the comparison. We may apply (3).

## The Hamiltonian derivation on the second term

The image of $V_J$ on cohomology of this completion can be computed by a regular derivation of (4). This does **not** require $V_J$ to preserve the slice in the original coordinates.

Indeed $W=pV_J$ is an odd derivation along $p$ with $DW+WQ=0$. On the coordinates in the comparison above choose an even derivation $I$ along $p$ with
$$
           I r_i=0,\qquad I(Qr_i)=-W r_i
$$
and zero on the chosen lifts of the slice generators. Then $W-(DI-IQ)$ vanishes on $r_i$ and $Qr_i$, hence factors through $p$ as a closed derivation on the slice. The identities remain valid on the three supported coordinates by the quotient rule. In the completed numerator the maps are continuous, and a single variation increases a retained pole order by at most one. All choices may be made equivariantly for the physical planar $SL_2$ by averaging the insertion over its compact real form. In particular the induced derivation on the planar field $x$ vanishes at $x=0$. Every other generator of (4) is a scalar for this group, while the homogeneous Hamiltonians giving $x$ have strictly positive polynomial degree and no invariant vector. Thus application of the derivation cannot decrease the number of planar letters.

Represent the slice class of $B'$ by its top shift residue times representatives in the invariant normal complex, the scalar $z$ cohomology and the planar complex. These can be taken homogeneous in the counts of (5). The test after applying $V_J$ needs **nine** planar letters, **two** exterior normal letters and no $z$. Indeed [the two cycle tests](two-cycles.md#direct-evaluation-on-a-global-class) first take the frame primitive of degree three, which has already been extracted in (2), and then use two $U$ and one $\Xi$ before applying $H$. Taking the residue, setting $z=0$ and projecting onto the specified planar degree commute with the corresponding cohomology tests.

The rows with $n=10$ cannot contribute because planar degree cannot decrease. The rows with $n=7$ have $h+a=5$. A single derivation, including its action on the shift residue, removes at most one of the five exterior $U,z$ factors. Setting $z=0$ leaves at least four $U$ factors in every surviving term. This also excludes the test. Consequently (3) has zero value on both normal cycles. By the [global-image detection](two-cycles.md) the seventh-order residual for this one choice through six lifts from the complementary support off the invertible pencils. This leaves the other pencil strata and the zero pencil to be tested.

Run `python3 -IB physical-pencil.py | cmp - physical-pencil.log` and the [normal scalar replay](scalar-normal.md) in this directory.
