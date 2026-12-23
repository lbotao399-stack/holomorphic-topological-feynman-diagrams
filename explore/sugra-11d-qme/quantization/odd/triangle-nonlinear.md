# The nonlinear equations at the triangle

In the [formal rank-one calculation](triangle.md) the supported relative group in ordinary degree fifteen and principal weight twenty vanishes. Here we finish the two-vector case. We work in the completion used there, without support on the cubic coefficients.

## The first differential with the full translation

Denote the dual of $Y_p$ by $\eta_p$ and the current duals by $\theta_{m,k}$. Use the two independent coordinate functionals $\ell_1,\ell_2$ on traceless diagonal generators, so that $\ell_3=-\ell_1-\ell_2$. Write $w_{i,n,b}$ for the coefficient of $z^{n-b}y_i^b$ on axis $i$ in (1) of the preceding calculation. For $n<3$ use the same Laurent duals $f_i,r_i,t_i$ as there. Differentiation in a low coefficient acts by its dual variable, and multiplication by that coefficient acts by negative differentiation in the dual. The vector action on coefficients and the dual bracket are taken with the same sign, the common sign being immaterial.

The part multiplying $\eta_0$ in the first differential is $T$. It contains multiplication by
$$
                      \sum_{i=1}^3 (N_i r_i +2M_i t_i).
$$
The remaining terms act by the substitutions
$$
 \begin{aligned}
 w_{i,n,b}&\longmapsto (n+1-b)w_{i,n+1,b} && (n\ge3),\\
 t_i&\longmapsto -f_i,\qquad
 \theta_{m,k}\longmapsto (k+1)\theta_{m,k+1}.
 \end{aligned}
$$
They preserve pole excess. The leading multiplication proves injectivity, including on the invariant summand. Write $D$ for the remaining differential, with no $\eta_0$. It uses (3) in the preceding calculation with $p>0$, the action of $L_{0,k}$ on the low duals there, and the substitution
$$
      w_{i,n,b}\longmapsto b\ell_i w_{i,n-k,b}
        \qquad (n\ge3,\ n-k\ge b,\ k>0)
$$
with the corresponding current ghost. This includes the low multiplications. The stabilizer bracket omitted from the translation gives its infinitesimal action in $[T,D]$, zero on torus invariants. Thus the first cohomology calculation reduces to $D$ modulo the image of $T$. Explicitly a representative $\eta_0 u+v$ obeys $D u=T v$ and $D v=0$. The latter follows by injectivity. Changing $u$ by a $T$-image is a change by a boundary with the corresponding change of $v$.

Take $C=5,K'=8$ in the [weight table](triangle.md#the-weights). The three adjacent spaces after retaining $\eta_0$ have exterior counts $g=0,1,2$. Use the sum of the indices $p,m$ of the remaining ghosts as the level $j$. Both $D$ and $T$ preserve $j$. At $g=1$ the possibilities are

* $j=0$, the currents $\theta_{0,k}$,
* $j=1$, $\eta_1$ and the currents $\theta_{1,k}$,
* $j=2$, just $\eta_2$ with scalar cost zero.

At level one projection of a $D$-cycle to its $\eta_1$ component is injective modulo $T$. In fact the bracket part into $\eta_1\theta_{0,k+1}$ sends $\theta_{1,k}$ to $(k+1)\eta_1\theta_{0,k+1}$. This is an isomorphism onto these components, commuting with $T$. If the $\eta_1$ component vanishes modulo $T$, the current components vanish as well. There is no incoming $D$ at positive level.

## Computing the required higher actions

We explain how to calculate the one-ghost action and the two-ghost bracket after the linear pairs have been removed. Write
$$
      V=R_*+W,\qquad W=\sum_{i=1}^3 W_i(z,y_i),
      \qquad \mathcal F=dz\wedge dV ,
$$
with $W_i$ of positive $y_i$ degree, including the low slots before Laurent pairing. At $W=0$ split the closed form directions into the Lie derivatives of the base, the indicated pure representatives and a complement on which wedging with the base is injective. This is the [linear calculation](triangle.md#slice-and-linear-homology), including the orbit directions before frame fixing. Use homogeneous stabilizer-equivariant splittings.

Fix the form orbit coordinates and their differential to zero. Fix also the vector coordinates of the wedge image and their differential to zero. In the supported blocks these are precisely the [Laurent pairs](rank-three.md#the-supported-pairs-and-the-curvature-term) in the [rank-one elimination](one-cubic.md#coordinates-and-the-weighted-filtration), with the additional low wedge and translation pairs of its linear calculation. The remaining ordinary pairs are eliminated by the same count contraction at positive count. The changes are invertible by their linear blocks in the completion. For the support ideal one keeps the low projections of the wedge equations. Modulo the supported coordinates the unpaired forms have nonnegative $E$ and their weight-zero part is a pure $dz$ form, so the wedge has no component in the supported equations. The other terms with exterior variables are nilpotent at each fixed order. The paired residue lines cancel between the two mates.

With ghosts zero the solution is $\mathcal F$, since $\mathcal F\wedge\mathcal F=0$ identically. Thus to first order in ghosts the scalar action is the Lie derivative tangent to the slice. Vectors can be taken modulo $(\mathcal F\wedge\beta)^\sharp$ for closed two-forms $\beta$. These vectors have zero action on $\mathcal F$, since they kill $z,V$. Their span continues to have the chosen complement as independent parameters. Indeed the form directions given by Lie derivatives of $\mathcal F$ and all pure representatives are killed by wedging with $\mathcal F$, and together with the fixed complement they still span by formal inversion.

To second order in ghosts the vector bracket is the bracket of these lifts corrected for their dependence on the scalar coordinates. For lifts $X,Z$ it is
$$
                    [X,Z]-\delta_X Z+\delta_Z X
 \tag{1}
$$
modulo wedge and stabilizer, with $\delta_X$ differentiating the coefficients through the scalar variation. This follows by differentiating the expansion of the vector ghost in the moving lifts. The correction to the form of order two in the ghosts enters the vector equation only by wedging with $\mathcal F$. Changing a lift by a wedge vector preserves (1) modulo wedges, since taking the Lie derivative of $\mathcal F\wedge\beta$ differentiates $\mathcal F$ by the same variation as in (1). In particular a lift already tangent to the required order can be used directly to that order. An additional vector at the order being projected changes a pure potential by an adjoint boundary. Its positive $y_i$ powers on the axes are zero by the linear calculation.

Put $E_i=y_i\partial_{y_i}$ and use $E_i^{-1}$ only on positive powers. For a monomial $F_i$ of $y_i$ degree $b>0$ let the horizontal vector $U_d(F_i)$ have components
$$
     -x F_i/2,\qquad c_j y_j F_i,\qquad
     c_i=\frac{d}{2b},\qquad c_{j\ne i}=-\frac12-\frac{d}{4b}.
$$
Extend by addition on the three axes. Directly
$$
        U_d(F)R_*=-R_* F,\qquad
        \operatorname{div} U_d(F)=\frac{d-3}{2}F .
$$
For $Y_1$ use $V\partial_z+U_1(\partial_z W)$. It is divergence free. The $z$ component gives $dV\wedge dV=0$ in the form variation, so the potential variation is the value of the vector on $V$. Its linear term vanishes and the quadratic term on each axis is
$$
           A_i=W_i\partial_z W_i+
            \tfrac12(E_i^{-1}\partial_z W_i)E_i W_i .
 \tag{2}
$$
One can remove all mixed terms at this order by horizontal divergence-free curls. For distinct $i,j,k$ and $a,b>0$, the curl in $i,k$ with potential $y_i^a y_j^{b-1}$ produces $\pm a y_i^a y_j^b$ on $R_*$. This commutes with $z$ differentiation on the coefficients. Write $\widehat Y_1$ for the corrected lift, and $A=\sum_i A_i$ for the pure quadratic term.

For $L_{1,0}$ write $L=\sum_i\ell_i E_i$ and take $R_* L+U_3(LW)$. The linear term again cancels. Its quadratic action on the axes is
$$
                         B_i=\tfrac32\ell_i W_i E_i W_i .
 \tag{3}
$$
The linear part of (1) for $Y_1,L_{1,0}$ is
$$
  R_*\sum_{i=1}^3(\partial_z W_i)
        \big[\ell_i(E_i-(E_j+E_k)/2)-L\big],
        \qquad \{i,j,k\}=\{1,2,3\}.
$$
Every term is a horizontal preserving field of nonzero torus weight and hence a wedge by the division argument in the preceding calculation. The constant bracket is zero.

For $Y_2$ take
$$
                       V\widehat Y_1+U_1(A) .
$$
Its divergence vanishes through order two since $\widehat Y_1 V$ starts with $A$. A horizontal vector at order three can cancel the next divergence by integrating its negative in $x$. It does not change the projection of the cubic action, since the horizontal derivatives of $R_*$ vanish on the axes. The potential variation vanishes through order two. The term $R_*$ times the unknown cubic part of $\widehat Y_1 V$ vanishes on the axes too. Thus the cubic action is
$$
                 C_i=W_i A_i+\tfrac12(E_i^{-1} A_i) E_i W_i .
 \tag{4}
$$
For the translation $Y_0=\partial_z$ the action on $W$ is exactly $\partial_z W$. The lifts above use no explicit $z$ outside $W$ and its derivatives to the indicated orders. Hence in (1) the bracket with $Y_0$ vanishes through order one for $Y_1,L_{1,0}$ and through order two for $Y_2$. This cancellation is needed even when a first cycle has a nonzero term $v$ without $\eta_0$.

## The projections and the ranks

Use $A,B,C$ as operators on scalar coefficients, by substituting (2)–(4) in a single slot with the Laurent rule above. For example the only low output of $A$ is the $y_i^2$ coefficient, equal to $3/2$ times the product of the $y_i$ and $zy_i$ coefficients. It acts as $\tfrac32 r_i\partial_{f_i}\partial_{t_i}$. At the scalar cost zero of the required outgoing row, a low output of $B$ cannot contribute since it gives a factor of $r_i$. Formula (4) has no low output.

Filter by total signed length as before. After the first differential, use the following projections of the next two differentials.

1. On a scalar $u$ with $Du=0$ modulo $T$, the second differential into the $\eta_1$ component is $Au$ modulo $T$. Its $\eta_2$ component vanishes.
2. From level one project the second differential to $\eta_1\theta_{1,0}$. For coefficients $u_{\theta_{1,0}}$ and $u_{\eta_1}$ it gives
$$
                 P u=A u_{\theta_{1,0}}-B u_{\eta_1} .
$$
   This target has scalar cost zero, so has no translation multiples. It receives no $D$-boundary. Neither the level-zero nor level-two cycles contribute to this projection, by the bracket calculation for $Y_1,L_{1,0}$.
3. When the second differential of a scalar cycle is exact on the first page, the third differential projects to $Cu$ in the $\eta_2$ component.

For each projection, terms from $v$ in $\eta_0 u+v$ would require a nonlinear translation action or a bracket with the translation at the orders checked in (1). The second-order correction to the representative in step 3 cannot contribute, since the quadratic action of $Y_2$ and the linear bracket with $Y_0$ vanish. Changes by a first boundary have zero projection there. The higher ghost terms in the differential, beyond the one-ghost scalar action and two-ghost bracket, cannot enter these projections. In the target degree the next possible exterior count differs by four. Increasing the count by five in one substitution would increase total signed length by at least four. The computations through length increase three therefore suffice.

Fix a torus balance $H$, the common horizontal degree on each axis counting an ordinary $b$ positively and a low dual $b$ negatively, excluding simple poles. If $q$ is signed scalar length excluding the same poles, then
$$
                   3H=3q+C-K'-3j,\qquad q=H+1+j.
$$
Thus $D$ preserves $H$ and $j$, and the chosen quadratic and cubic projections preserve $H$ by increasing $q$ and $j$ together. No balance separation is needed for the other higher terms. In particular the projection in step 2 detects just level one for the same $H$.

Write $V_j$ for the middle spaces after translation and permutations, with $g=1$ at level $j$ and this balance. Let $D_j$ denote their outgoing first maps. On the scalar source and the level-one middle space form the two joint matrices
$$
                   M=(D,A,C),\qquad N=(D_1,P)
$$
by stacking rows. The rows of $A,C$ are the $\eta_1,\eta_2$ projections. They respect the translation quotient because the scalar substitutions commute with translation, as do those entering $P$. Use the first matrix restricted to its $D$ rows, denoted $D_{\rm in}$, to check
$$
              \dim V_0=\operatorname{rank}D_{\rm in}
                              +\operatorname{rank}D_0 .
 \tag{5}
$$
This proves level-zero exactness at every balance. By injectivity of the level-one projection, the rank gain from $A$ is at most $\dim\ker N$. Indeed the second differential has square zero on the first cohomology, and step 2 kills its image. The gain from $C$ is at most $\dim V_2$. Hence
$$
       \operatorname{rank}M+\operatorname{rank}D_0+
       \operatorname{rank}N
                    \ \le\ \dim V_0+\dim V_1+\dim V_2 .
 \tag{6}
$$
Equality forces the second differential to fill $\ker N$ and the $C$ projection to be onto on the simultaneous kernel of $D,A$. On that kernel the second differential vanishes on the first cohomology by (5), the level-one injection and the zero $\eta_2$ projection. Step 3 now removes the entire remaining possibility. More explicitly a surviving second cycle projects at level one into $\ker N$, which is filled by second boundaries independently of the level-two projection. Thus a class with zero level-two projection is already zero at this step. The third boundaries with the prescribed level-two projections exhaust the rest.

## Finite verification

For each letter its contribution to total horizontal degree is at least $h/2-2c$ in the [weight table](triangle.md#the-weights). This gives $3H\ge-6$. Before inserting the $\lambda_i$, the contribution on each axis is at most $4c+2h$ per letter. Hence every axis has degree at most $36$. For $H\ge13$ the replay uses only pole-preserving parts of the joint matrices and the leading multiplication in $T$. Indeed $D,A,B,C$ preserve or lower pole excess. The translation quotient has the asserted associated graded since its leading multiplication is injective. The ranks of the joint matrices on the associated graded are lower bounds for the actual ranks. This argument applies to the stacked matrices directly, without assuming an individual rank gain on a kernel lifts.

On these graded matrices no differentiation of $\lambda_i$ remains. Any differentiated cubic slot of $A,B,C$ would require at least one low multiplicand and would lower excess. At $H>36$ all three smoothing powers are positive. Division by $\Lambda=\lambda_1\lambda_2\lambda_3$ identifies the graded matrices with those at $H-3$, including the permutation and translation relations. Thus the balances $-2$ through $36$ cover every case.

The [replay](triangle-nonlinear.cpp) sorts the three signed multiplicity profiles by axis and imposes the sign-twisted stabilizer relations as in the [preceding ranks](triangle.md#ranks). The first rows in each stacked matrix split by these profiles. Eliminate those rows locally, then eliminate the remaining rows globally, including the permutation sign for reordering each output. The arithmetic is modulo $1009$. All denominators are units. The dimensions of the quotients are unchanged since the translation has a unit leading term and the permutation projector is defined with six inverted. The modular ranks bound the characteristic-zero ranks below. Both (5) and (6) saturate already with these bounds.

The [full table](triangle-nonlinear.log) gives the following last three balances. The first two ranks sum to $\dim V_0$. The next three sum to $\dim V_1$, and the cubic gain is $\dim V_2$.

| $H$ | $\dim V_0$ | in | out | $\dim V_1$ | out | extra from $P$ | gain from $A$ | $\dim V_2$ | gain from $C$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
|34|24528|22694|1834|6130|1269|12|4849|3|3|
|35|24895|23003|1892|6159|1279|13|4867|3|3|
|36|29724|27100|2624|7506|1774|23|5709|8|8|

Together with the six-vector calculation this exhausts the requested degree. Length is bounded below, each homogeneous step is finite at the given weights, and the completion permits the successive corrections in increasing length.

Run in this directory.

```sh
out=$(mktemp -d)
trap 'rm -rf "$out"' EXIT
c++ -std=c++20 -O3 triangle-nonlinear.cpp -o "$out/triangle-nonlinear"
"$out/triangle-nonlinear" | cmp - triangle-nonlinear.log
```
