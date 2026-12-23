# The two-end transfer of a local defect

Use the [interval fields and pairing](../../../walls/slab.md) on $[0,1]\times\mathbb C^5$. Use $x$ for the interval coordinate, $t$ for the wall coefficient and $u$ for a heat time. Work on the strict divergence-free fields with bulk potential modulo gradients. Keep both gauge fields and the harmonic fields
$$
                  X(x)=\bar X,\qquad Y(x)=dx\,C.
$$
Here $X$ is the absolute vector, $Y$ the relative potential and $C$ the odd potential on the fivefold. The corresponding odd two-form is $b=\partial C$. Take finite holomorphic differential polynomials with the full exterior wedge at each vertex and no normal derivatives.

At each fixed determinant order, the following operation produces **local integrated symbols** on those four fields. Use the connected heat expansion of the [wall calculation](../../wall/heat.md), with the interval kernel on every bulk edge. Evaluate on harmonic inputs with holomorphic momenta of sum zero. Take the full time integrals from zero to infinity, as specified below. Write $U$ for the result before dividing by $t$, and $U'$ for the sum with one distinguished insertion. The [interior and wall defects](../../wall/heat.md#the-two-identities) of the original input are $R,H_1,H_2$ with the walls in the same complex orientation. Then
$$
 \boxed{\quad
 R_{10}(U/t)=\frac1t U'(R,H_1,H_2) .
 \quad}                                                        \tag{1}
$$
Here $R_{10}$ is the integrated ten-dimensional heat equation, including the tree brackets. Its loop parameter is $\hbar/t$, open inverse pairing $B^{-1}$ and closed inverse pairing $t$ between the vector and the potential. On $b$ the closed edge differentiates the potential end, as in [primary sewing](../../../../type-i/README.md#signed-primary-bv-sewing). A choice of solution on the slab is unnecessary for (1). The statement concerns local holomorphic symbols. It asserts no infrared limit for arbitrary space-dependent tests.

## Holomorphic evaluation

Initially use finite times $0<\epsilon\le u\le L$. The interval heat edge from a potential at $x$ to a vector at $x'$ has spatial part
$$
                  N_u(x,x')\,dx-D_u(x,x')\,dx'
$$
for the Neumann and Dirichlet kernels. On each image its complete real form is $k_u(r)\sqrt u\,d(r/\sqrt u)$ with $r=x\pm x'+2m$, $m$ an integer and $k_u$ the line Gaussian of [the half-space computation](../../wall/heat.md#the-contraction-before-strict-restriction). Include the five complex heat rows on every edge, open or closed. Take the coefficient of the common five antiholomorphic differentials, integrated over all relative positions. It suffices to put the common top form on one external field and the scalar component on every other field. The holomorphic exponentials balance at the centre. Equivalently take their Taylor series and integrate polynomials in relative positions against the Gaussians. A diagonal self-edge is zero by the five pulled-back complex rows.

The [sector formula](../../wall/heat.md#bounds-for-ordered-heat-times-on-the-half-space) now has scalar exponential one. Indeed the source has no antiholomorphic exponential part and the holomorphic coordinates have no pairwise contractions. For a connected graph with $l$ loops, write $y$ for its five columns of conserved edge currents, $C_{\rm cyc}$ for a cycle basis and $u$ for the diagonal time matrix in matrix formulas. Then
$$
 y=y_0+C_{\rm cyc}^{\mathsf T}J,\qquad C_{\rm cyc}u y=0 .
$$
The particular solution $y_0$ is time independent. Each derivative on an edge uses its signed current. The complex part supplies exactly the $5l$ current differentials $dJ$, with the original complex heat constants and orientation. No relative test differential is substituted since the chosen top form sits at the centre. Products with any number of external derivatives are polynomials in momenta with coefficients smooth in all ordered ratios $\sqrt{u_i/u_{i+1}}$. In particular the complex part is horizontal for dilation of all times.

At finite cutoffs apply the Wick identity of [the two local defects](../../wall/heat.md#the-two-identities) to the full interaction, including the two walls. The free differential on the outer tests vanishes. One obtains equality of the sum with a heat mark at $L$ and the sum with a heat mark at $\epsilon$ plus the insertion of the boundary derivative of the bulk input. The latter uses the lower tangential value minus the upper one. The equality can be evaluated on the symbols just specified, since integration by parts on the centre imposes total momentum and in the relative variables the integrands are Gaussian times polynomials. Contracting two slots already in a connected component is included on the left. Thus the heat mark need not be a bridge.

## Both endpoints of the time integrals

First take $\epsilon$ down to zero. For bounded times use a partition of unity on the interval to separate the interior and the two collars. A shrinking component with all endpoints close to a given boundary uses the direct and reflected images in that collar. In the interior only direct images can survive. All other images with separation bounded below have exponential decay with all derivatives in inverse powers of the shrinking times. The sum over non-nearest translates has the same bound by Gaussian summation. In an ordered sector one may treat a rapidly decreasing edge as a smooth kernel, integrating the remaining small real edges by the greedy row change of [the half-space proof](../../wall/heat.md#bounds-for-ordered-heat-times-on-the-half-space). More explicitly, for times at most one use the coordinates $\xi_i=r_i/\sqrt{u_i}$ on independent local rows in each connected real component. Keep one unscaled centre when the rank is deficient by one. Every remaining scaled local row is a linear combination with coefficients given by constant multiples of earlier square-root time ratios. The independent edge differentials supply $d\xi_i$, cancelling the scalar Jacobian. The other rows, the derivatives of the original positions and the relative harmonic $dx$ factors have polynomial bounds in $\xi$ against the Gaussian. The position restrictions are indicators with almost everywhere limits at each isolated zero face. Edges with nonlocal images have bounded smooth coefficients in $\sqrt u$ before this coordinate substitution. The local estimates apply also to disconnected small subgraphs, since each free centre ranges over a bounded interval. Partition functions are bounded multipliers for this estimate only.

On the lower section the time form with one mark limits to the sum of the individual collapsing faces by eliminating one ordered ratio in each component of the differential form. The argument and sign are those of [the lower face](../../wall/heat.md#the-common-lower-face). Horizontal degree leaves one collapsing component. Its contribution, together with the boundary derivative, inserts precisely $R,H_1,H_2$. A bulk vertex at the upper wall has the opposite orientation. The relative sign under reflection is treated below. The other edges have times in $(0,L]$.

For the other limit, in an ordered sector split the times at one. For $u\ge1$ the spatial part of the interval form is $dx$ plus an exponentially decaying form. The time part decays as well, by the sine and cosine series with positive eigenvalues $\pi^2 m^2$, $m\ge1$. For the ordered large times $u_1\le\cdots\le u_s$ use
$$
  v_1=1/\sqrt{u_1},\qquad v_i=\sqrt{u_{i-1}/u_i}\quad(2\le i\le s).
$$
The large real forms extend smoothly to the cube because $1/\sqrt{u_i}=v_1\cdots v_i$. The ratio across the split is the product of the square root of the largest small time and $v_1$. Thus the complex rows remain smooth there. These estimates prove absolute convergence of all unmarked integrals and of the integrals with one distinguished input. They apply coefficientwise in the external momenta. The upper section is $v_1\cdots v_s=L^{-1/2}$. For a term omitting $dv_i$ solve for $v_i$. Its pullback uses the other differentials with no singular Jacobian. Bounded convergence gives the sum over $v_i=0$, without terms from intersections. This also treats a sector having no small times.

## Factorization at the upper faces

On $v_i=0$ contract each connected component formed by the finite-time edges, including isolated vertices. The remaining edges have infinite times with fixed ratios. Their real kernels are the harmonic inverse pairing. The complex currents on these edges solve the current problem of the contracted graph. Indeed choose a spanning forest inside the finite components and complete it to a tree. The equations for cycles within each component are unchanged. Divide each other cycle equation by the largest time. Only its infinite edges remain, with the given positive ratios. Those equations and the momentum balance on each component uniquely fix the outer currents. Any loop edge of the contracted graph has zero such current and zero current differential, so gives zero.

In this cycle basis the wedge factors into outer current differentials and the inner ones evaluated **at fixed outer currents**. Differentiating an inner current through its external momenta would give a linear combination of the already wedged outer current differentials. Such terms vanish. Thus the $j$ infinite edges must supply all $j-1$ ratio differentials. For outer loop count $l'$,
$$
                          j-1=5l'.
$$
The finite components must each supply their whole time degree. Their integrals are exactly $U$ evaluated on harmonic external slots, since the outer real edge is $dx$ on the potential and one on the vector. Each holomorphic derivative at a finite component acts also on every incident outer edge. This gives the full product rule on the ten-dimensional insertion. Summing the orderings of the finite edges gives their independent time integrals by absolute convergence.

The outer time integral represents the same projective contact as the lower-mark convention of the ten-dimensional calculation. For each ordering, the section with largest time fixed and the section with smallest time fixed meet every positive dilation orbit once. The shape form is invariant and horizontal. For the sign one may use coordinates $\log u_j$ and the successive differences $\log u_{j+1}-\log u_j$. Replacing the first scale coordinate $\log u_1$ by $\log u_e$ adds the sum of the differences with determinant one. The orientation in each heat-mark sum uses **increasing** normal time first. Moving the odd mark through the earlier time factors gives the cancelling sign $(-1)^{j-1}$ for a mark in position $j$. For finite components, take the finite edge contractions first. All unmarked propagator blocks are even, and on the upper section the infinite block contains the one odd mark. The same ordering yields the iterated Wick sign. The scalar Gaussian constants factor because loop numbers add. Labelled vertices with their factorials give one distinguished defect on the lower side and the ordinary exponential of connected components on the upper side. The tree case $j=1$ gives the ordinary harmonic bracket without a time integral.

Finally, an outer graph with $a$ vertices, $c$ closed edges and $o$ open edges has $l'=c+o-a+1$. Dividing the full expression by $t$ gives precisely the ten-dimensional factors,
$$
           (\hbar/t)^{l'}t^c t^{-a}=\hbar^{l'}t^{-o-1}.
$$
This proves (1). The argument uses separate limits at zero and infinity. The equality has been obtained without assuming that propagation on the slab commutes with either limit term by term before the sector calculation.

## Reflection

Under $x\mapsto1-x$ simultaneously reflect $X$ by pullback and $Y$ by minus pullback. The interval edge is invariant with this field sign, since its real differential changes sign in both the spatial and time terms. The bulk pairing is invariant for the same reason. The harmonic slots $\bar X,C$ are fixed. A bulk density with $w$ potentials transforms by $(-1)^{w+1}$, from the $w$ signs and the interval orientation. A wall density is moved to the other wall with positive sign in the common complex orientation. Thus for bulk inputs with only odd $w$ and identical wall inputs, the two wall defects are equal after exchanging gauge factors. The transferred interaction has that same exchange symmetry. In particular deleting a pure-vector bulk term that had cancelled an error at the lower wall leaves equal errors on both ends of the symmetric slab.

[Power count, first two vertices and the odd term](order.md) · [Arithmetic checks](transfer.py)
