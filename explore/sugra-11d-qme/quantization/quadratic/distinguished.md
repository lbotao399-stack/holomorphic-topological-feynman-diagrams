# The distinguished double root

Use the [same lower solution](../frame-insertion.md). On the map-rank-three, transverse-rank-three orbit the [first two tests](cusp.md) leave support on
$$
         a=b=0,\qquad F_2|_{\ker F_1}=c z^2\,dz\wedge dy .
$$
We give a test on $c\ne0$. In the scalar complex below only exterior counts two and six need to be tested. In count two it suffices to test germs on two affine charts. In count six only the class on their analogue at a later stage, in the first Čech cohomology of that cover, is needed. This does not establish vanishing in those two tests.

## Choosing the lift

Here $X\subset O$ has the meaning of the [support argument](three-physical.md#supports-and-lower-fields). We may arrange that the further supported lift on $a=b=0$ is killed by all three insertions $\Delta_9,\Delta_7,\Delta_5$. Indeed their values on $O$ vanish by the [regular comparison](regular/puncture.md), the [degree-seven](regular/seventh-seven.md) and [degree-five](regular/seventh-nine.md) calculations and the [group detection](regular/cube.md#detection-by-group-insertions). Equivalently project the class on the regular frame itself to the coefficient with no group generator.

For precision this last projection works also on support in $X$ or on any subsequent invariant closed subset. Use the same two regular parameters before adding the extra support. The [connection substitutions](regular/radial.md) act on the new localizations by the quotient rule. One may take the additional support resolutions after the comparison, using lifts of the parameters in the scalar algebra. Indeed the removed ordinary pairs have a stable ideal, and on the paired locus the extra equations are the scalar equations. For the initial extra support in $X$ these are the two first-jet parameters. For the next equations use the plane coefficients of $H_y$ of order two, with $H$ the [scalar potential](../odd/regular.md#the-scalar-differential). On $X$ these are the corresponding three actual jet coordinates. The change of the other jets only involves ordinary paired variables or the already supported variables. Equivalently take the Laurent row in the extra parameters using the actual scalar coefficients as coordinates before contracting the other pairs. A power-series change by an element of an ordinary pair ideal expands the inverse in that ideal, to finite order at each ordinary pair degree. The simple supported pair residue eliminates its own variables. The group generators used in [the splitting](regular/cube.md) act as multipliers throughout the support maps. In particular the correction of the degree-five generator is polynomial even at $f=l=0$ in those formulas. The scalar projection is compatible with forgetting the extra support. The comparisons on $X$ use the same completed moving frame as the absolute supported calculation. On restriction to $c\ne0$ one may alternatively use the new frame below and naturality of the three group insertions.

Start with the [global lift](cusp.md) and consider its restriction to $O$. Project to that scalar summand on the support $a=b=0$. The difference maps to zero on the regular frame and hence to zero on $O$ by injectivity there. It comes from the previous complement by the support sequence. For the global adjustment one can first project the lift on $X$ before imposing the two later supports. The discarded class comes from $O-X$ and the boundary extends as in [the change of lift](three-physical.md#changing-the-supported-lift). More explicitly take the discarded class on $a=b=0$, and let its image on $X$ be the difference there. Adjust the lift on $X$ by this image, using the just stated global boundary. Its restriction now has the projected class on $a=b=0$ as a preimage. The difference of any two preimages on $a=b=0$ comes from the union of the two preceding opens in $X$. This is the whole corresponding complement in the prior global support, so the last correction extends by naturality too.

## The remaining exterior count

Set $c=1$ by the torus of [the three-square frame](regular/puncture.md), where $c$ has weight $-7$. At $a=b=0$ the shear $z\partial_y$ preserves $c$. The remaining changes besides $SO_3\times\mu_7$ have affine four-dimensional fibres. Thus use the [absolute moving frame](../mixed-support.md#a-moving-frame-for-absolute-cochains) with only the torus normalization added. The insertions read the exterior group factors on this chart, so it suffices to keep frame degree zero. Pair $l=Y_{1,1}$ with its differential, whose coefficient at $A_{0,0}$ is $-2c$. Remove the torus ghost by the differential of the normalization of $c$. The equations for these two ghosts have invertible determinant on the indicated support. The supported pairs of the [repeated-root frame](cusp.md#linear-pairs) work with this choice of translation. Four remaining scalar coordinates have strictly negative powers,
$$
          Y_{0,1},\quad Y_{0,2},\quad Y_{0,3},\quad Y_{1,2}.
$$
In particular $Y_{0,4}$ and $Y_{1,3}$ are still regular.

We can use the [scalar lift](../odd/regular.md#the-scalar-differential) with the two constrained ghosts solved for and the paired coordinates set to zero. Indeed at $q$ this lift is a comparison after removing the ordinary pairs. Perturbing by the potential $z^2y$ raises Taylor order by one relative to $q$. Inversion on the complementary adjoint pairs therefore proceeds in increasing Taylor order, as in the [cubic calculation](cusp.md#linear-pairs). The lifted form terms have a common $dz$, the vector lift is linear in the exterior variables and the two constraint equations solve linearly for the omitted ghosts. In the fixed scalar algebra the differential raises exterior count by **exactly one**. This description uses the absolute fixed complex after pairing the rotations, with the group factors read by the intrinsic projection. It does not discard a rotation curvature in a relative complex.

Give $(x,y,z)$ weights $(1+t/2,t,1)$, $2/3<t<1$. Subtract half the spatial volume weight on forms and use effective weight equal to spatial weight minus $\mu$ times degree, where $\mu=1-t/4$. Both $dz\wedge dq$ and $dz\wedge d(z^2 y)$ have effective weight zero. For the scalar letters the effective weights are
$$
 Y_{i,w}\colon i-2+t(w-1),\qquad
 D_{v,s}\colon v+2s-1+t(s-3/4).
$$
The four scalar supports have negative generator weights. All other commuting scalar deviations have positive weight. The more general jet coordinates before scalar restriction obey the same positivity outside the low pairs. In order two, a coefficient with a transverse direction has larger weight than the supported low terms or belongs to a complementary scalar or nonscalar pair. One may first reduce those ordinary pairs in the three-square completion. The scalar filtration by signed length is finite in each weight since only finitely many exterior letters have nonpositive weight. In the ordinary jets, a possible transverse coefficient of lowest weight in order two has spatial degree $1+t/2+3t$, which exceeds $3+t$ for $t>4/5$. It suffices throughout the preliminary comparison to use $4/5<t<1$, and then use the scalar weight equations.

At the center $H=z^2 y$ the linear action of $A_{v,s}$ reaches $Y_{v+2s+1,s+1}$ with nonzero coefficient. In the [lift recursion](../odd/regular.md#the-scalar-differential) the $a(z,H)H_z$ term has positive coefficient, and the other contributions have nonnegative coefficients by downward integration. The two omitted ghosts account for the two removed coordinates. For $s\ge1$ the image of $D_{v,s}$ is a multiple of $Y_{v+2s+2,s}$, and the $s=0$ action is zero. Thus the linear cohomology consists of
$$
  Y_{i,w}\quad (0\le i\le 2w-2),\qquad D_{v,s}\quad(v,s\ge0).
$$
Here $D_{v,s}$ is read on the original $y$ data. Its vector representative for $s\ge1$ is corrected by a multiple of $A_{v+3,s-1}$. The four poles are retained. None of the surviving letters can produce a boundary on the linear page.

For a monomial with $n$ exterior letters define its two integer sums by
$$
 W=\sum_{Y_{i,w}}(i-2)+\sum_{D_{v,s}}(v+2s-1),\qquad
 V=\sum_{Y_{i,w}}(w-1)+\sum_{D_{v,s}}s ,
$$
with signed multiplicity on the indicated letters. The effective weight on these letters is $W+t(V-3n/4)$. The four translation residues contribute $-8\mu$, the other paired residues zero and the four passive support degrees $-4\mu$. In degree $T+12$ and principal weight $5T$ the required effective weight on the scalar letters is therefore
$$
 (2+5t/4)T-\mu T=T+3tT/2 .
$$
At $T=11$ this gives
$$
                W=11,\qquad V=(66+3n)/4 .
$$
In particular $n=2$ modulo four. An increase of degree by one with one added ghost changes $(W,V)$ by $(-1,1)$.

## Removing count ten

The cost $5W+4V$ on a scalar word is $121+3n$. Each form letter costs $5i+4w-14$ and the four compulsory poles cost $19$ together. An exterior letter costs $5v+14s-5$. The least fourteen exterior costs sum to $216>121+42-19$, and later letters cost more than three each. At $n=10$ there are $58$ words.

On the differential increasing signed length by one filter by the sum of exterior second indices $s$. The preserving step is
$$
       QY_{i,w}=-(w+1)\sum_{v=0}^{i}D_{v,0}Y_{i-v,w+1},
       \qquad QD_{v,s}=0 .
$$
Indeed the displayed vector inputs act by $z^v\partial_y$. The order-two changes in the eliminated ghosts multiply the central form on this page, hence only affect omitted coordinates. A vector bracket increases the sum of second indices by one, as follows from the two weights applied to one letter and its two-ghost output. All other vector actions on a form increase it. This finite filtration is applied after the linear calculation, including for the poles.

The [matrix](distinguished.py) at this step has dimensions and incoming rank modulo $251$
$$
         147665\longrightarrow58\longrightarrow0,\qquad
         \operatorname{rank}_{\rm in}=58 .
$$
The integer matrix has the same full row rank in characteristic zero. Thus the fixed scalar terms at ten and all higher counts are absent for the full differential. Run `python3 -IB distinguished.py | cmp - distinguished.log` for the [replay](distinguished.log).

## Successive tests in the two lowest rows of the potential

For $r\ge3$ use additional support in
$$
    Y_{0,j+1}\quad(3\le j<r),\qquad
    Y_{1,j+1}\quad(2\le j<r/2).
$$
There are $k=r-3+\lceil r/2\rceil-2$ such coordinates. Write $A=(r+1)Y_{0,r+1}$ and, for even $r$, $B=(r/2+1)Y_{1,r/2+1}$. For odd $r$ take $B=0$ with no second parameter. Consider the open $(A,B)\ne(0,0)$. These are support triangles **in the fixed scalar complex**. In particular they do not require the additional conditions to be invariant under the original nonlinear action on jets. Localization uses the differential on the inverse of a coordinate and the all-negative Laurent row for support. All these operations preserve the grading by exterior count plus the added localization degree, as well as taking the finite-component invariants.

Put $t=2/r$ in the weight formula. Now the center is
$$
      R=q+H,\qquad
      H=z^2y+\frac{A y^{r+1}}{r+1}
                 +\frac{B z y^{r/2+1}}{r/2+1},
$$
omitting the last term for odd $r$. The new supports have negative effective weights. Every commuting deviation outside the supports and the parameters has positive effective weight. On $A\ne0$, pair $Y_{0,r}$ with its differential, whose coefficient on $D_{0,0}$ at the center is $-A$. On $B\ne0$ pair $Y_{1,r/2}$ instead, with coefficient $-B$. These coefficients follow by the ordinary $y$ derivative in the scalar action. The solved $z$ translation contributes nothing to this pair since the coefficients of $Y_{1,2}$ and $Y_{0,2}$ vanish at the center. The linear torus constraint is unchanged there. Each pair can be taken formally in the supported coordinates. Modulo them the indicated coefficient is the displayed unit. Replacing $D_{0,0}$ by this differential, the top supported residue then sets both members to zero. The coefficients of other ghosts in this chosen differential may be retained in the change of coordinates.

### No vector survives on either chart

We prove this at every center above. Use the spatial weights $(r+1,2,r)$ on $(x,y,z)$. The entries of $d_h R$, where $d_h$ differentiates in $x,y$, are the three $x^i$ and the nonzero polynomial
$$
                    H_y=z^2+A y^r+Bz y^{r/2}.
$$
They form a regular sequence. For a homogeneous divergence-free vector field $X$ preserving the two-form, [horizontal division](adjacent.md#the-two-horizontal-gaussian-calculations) gives $Xz=u(z,R)$, $XR=v(z,R)$, $u_z+v_R=0$, with polynomial $u,v$.

Over a field containing $z^{1/r}$ choose a nonzero horizontal critical root $y_*=d z^{2/r}$. Such $d$ exists since the polynomial $1+A d^r+B d^{r/2}$ is nonconstant with constant coefficient one. The multiplicity is one or two. Write $m$ for one plus this multiplicity. The case $m=3$ can occur when $r$ is even and $B^2=4A\ne0$. Set
$$
  R'=R-H(z,y_*),\qquad
  \eta=(y-y_*)\left(\frac{H(z,y)-H(z,y_*)}{(y-y_*)^m}\right)^{1/m}.
$$
This change is invertible formally at the chosen root after adjoining the requisite constant and fractional powers. Then $R'=q+\eta^m$. The volume in $(x,\eta,z)$ has density $\phi(z,\eta)$ with
$$
 \phi(z,0)=C z^{-\gamma},\qquad C\ne0,\qquad
 \gamma=\frac{2(r+1-m)}{rm}>0 .
$$
Indeed the $m$th Taylor coefficient of $H$ at the root has weight $2(r+1-m)$ in the displayed spatial weights. The new output $v'=XR'$ still satisfies $u_z+v'_{R'}=0$ in $(z,R')$. Both series have coefficients with nonnegative powers of $z^{1/r}$.

Take the normalized three-dimensional algebraic Gaussian in $x$ with formal variable $p$ in the exponential $\exp(-pq)$. In $\eta$ take the linear functional
$$
 \langle\eta^{mj}\rangle=(1/m)_j p^{-j},\qquad
 \langle\eta^l\rangle=0\quad(m\nmid l),
$$
where $(a)_j=a(a+1)\cdots(a+j-1)$ and $(a)_0=1$. On each monomial this gives $\langle g'\rangle=p\langle m\eta^{m-1} g\rangle$. Thus the product functional satisfies
$$
 \langle(R')^j\rangle=(3/2+1/m)_j p^{-j},\qquad
 \partial_z\langle\phi u\rangle+p\langle\phi v'\rangle=0 .
$$
The second identity follows by applying integration by parts to the divergence in the new coordinates. All moments are coefficientwise finite. Write $u=\sum u_j(R')^j$, $v'=\sum v_j(R')^j$. The coefficient at $p$ gives $v_0=0$. If $n$ is the least index with $u_n\ne0$, then $v_j=0$ through $j=n$. At $p^{-n}$ only the constant term of the density contributes. The two equations are
$$
 u_n'-\gamma u_n/z+(n+3/2+1/m)v_{n+1}=0,\qquad
 u_n'+(n+1)v_{n+1}=0 .
$$
It follows that $(1/2+1/m)z u_n'+(n+1)\gamma u_n=0$, impossible for a nonzero polynomial in $z^{1/r}$. Thus $u=v'=0$. The [horizontal three-form division](adjacent.md#the-two-horizontal-gaussian-calculations) now makes $X$ an adjoint boundary.

In the scalar lift one can finish directly. Preservation gives a planar $z$ component and $R$ component as above. When both are zero the remaining scalar field is $b\partial_y+hE_x$ and satisfies $bH_y+2q h=0$, $b_y+3h+2q h_q=0$. Eliminating $h$ and expanding in $q$ shows $b=0$: the constant term must vanish, and at each subsequent power the previous coefficient has derivative zero, forcing the next coefficient times a nonzero multiple of $H_y$ to vanish. Thus the projected linear system after the two translation pairs and the torus condition has no scalar vector kernel. Indeed an element of this kernel reconstructs a vector preserving the full center, since the solved ghosts impose precisely the omitted equations.

### The degree and the connecting images

Filter the scalar row by signed length in deviations from the homogeneous center, keeping the parameters as coefficients. The linear differential on the still supported coordinates is zero once the translation and frame pairs are removed. This also follows from the effective weights. A vector $D_{v,s}$ acting on a central coefficient reaches a form of effective weight $v+2s+t(s-1)$, which is positive except at the removed translation. The corresponding value for $A_{v,s}$ is $v+2s-1+ts$, positive apart from the removed $A_{0,0},A_{1,0}$. The higher terms increase the signed length. The calculation is finite at fixed effective weight outside the parameters.

On either affine parameter chart and their intersection, the linear differential from form coordinates onto the residual ghosts has full row rank in every weight by the preceding argument. It splits over that chart since its maximal minors generate the unit ideal and the target module is free. The remaining commuting algebra and the passive poles give cohomology only in exterior count zero after extracting the extra translation residue. In particular the higher differentials vanish. A change of chart gives the same conclusion without choosing a global splitting. Take the character summand of the original scaling, or take the finite stabilizer invariants, after this calculation. These operations are exact. For odd $r$ there is just one chart. For even $r$ the two charts allow in addition the quotient of the overlap cohomology by the two images, in Čech degree one.

Consequently the layer contributes only in exterior count $n=k+1+j$ measured in the original scalar complex, with $j=0$ for one chart and $j=0,1$ for two. This equality uses the $k$ support shifts, the one translation residue and the cover degree. Through $n=10$, the counts $2$ modulo four occur only at
$$
 \begin{array}{c|r|r|r}
 r&k&j&n\\\hline
 4&1&0&2\\
 6&4&1&6\\
 9&9&0&10 .
 \end{array}
$$
The original count-ten calculation already removes the last line. The tail after the listed layers has more additional support coordinates than the two required counts, hence vanishes in them by its localization shift. For either remaining count, lift to the indicated closed support by the preceding vanishings and test the class on that layer. Its vanishing suffices. A different lift can differ by a connecting image from the earlier opens. For $r=4$ the test is the compatible pair on the charts. For $r=6$ it is the overlap quotient alone. These statements concern the original scalar coefficient, after which the global adjustment uses the first paragraph. Determining whether both tests vanish modulo the preceding connecting images remains open.

## Two refinements of the tests

In count two the $r=4$ result of any chosen lift is detected on passing to the field $\mathbb C(A,B)$ of the two leading coefficients. In fact on either chart the linear calculation in signed length gives locally free modules: after removing the translation the remaining modules of form coordinates are kernels of split surjections of free modules, and the polynomial and pole powers use only tensor products and symmetric powers. Thus restriction to the fraction field is injective on that page. Since there is just one exterior count on each chart, it is injective on cohomology too, by the finite filtration. This argument uses localization **before** taking the differential. It does not presume that the parameters are closed in the nonlinear equations. The two charts therefore give just one rational test, still modulo the restriction of the connecting image from $r=3$.

In count six the lift to the four extra support equations preceding $r=6$ is unique for a fixed input on the distinguished-root chart. The earlier layers at $r=3,4,5$ have counts $1$, $2,3$, $4$ respectively. Thus the earlier union has zero groups in both counts five and six. The restriction at $r=6$ is injective since the remaining layers start at count seven. In particular there is no preceding connecting image **within this chart** to divide out from the overlap quotient at $r=6$. This does not assert a unique global choice of lift before reaching the chart.

Here are finite bounds on both tests after linear elimination. Write $r=2m$. In the two rows below there is exactly one ghost, represented by the extra translation. Each remaining ordinary form contributes positive cost $mi+w-2m-1$ to $mW+V$. Each further pole contributes the absolute value of its negative generator cost. The displayed pole contribution includes one inverse of every supported coordinate in the scalar row, including the pole paired with the translation. Count the exterior letter $D_{0,0}$ with its unshifted cost $-m$.
$$
 \begin{array}{c|rr|r|r|r|r}
  r &W&V &mW+V&\text{pole cost}&
       \text{remaining cost}&\text{largest }mi+w\\\hline
 4&12&17&41&11&32&37\\
 6&16&16&64&24&43&50
 \end{array}
$$
Indeed the scalar word in the test has exterior count one, so relative to the original count $n$ its two sums change by $(n-1,1-n)$. The pole costs at $r=4$ are $4,3,2,1$ in the $i=0$ row and $1$ in the $i=1$ row. At $r=6$ they are $6,5,4,3,2,1$ and $2,1$. These are bounds on the terms left on the signed-length page. They do not impose a truncation on the original perturbative theory.
