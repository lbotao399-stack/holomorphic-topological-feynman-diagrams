# The absolute rank-two support group

Independent calculation by Codex, tensor transfer, 2026-12-20.

## Result and hypotheses

Use the absolute complex, finite Taylor cochains and the two gradings of [the chart calculation](CHART.md). For a formal closed two-form $F$ in five variables write $F_j$ for its homogeneous term of Taylor order $j$, $f=F_0$ and $\iota_D\nu=F\wedge F/2$, where $\nu$ is the chosen volume. On $\operatorname{rank} f=2$ set $K=\ker f$, $B=(dD)_0|_K$. Write $h$ for vector cochain degree plus all Čech degrees, including support, so the ordinary degree is $h+w$ at form count $w$.

**On the open $f\ne0$, absolute hypercohomology supported on $\operatorname{rank}f=2$ vanishes at principal weight 25 for**
$$
 (w,h)=(9,h\le8),\qquad (11,h\le6).
$$
**The part supported where $\operatorname{rank}(dD)_0\le2$ vanishes whenever $h\le10$, as does the part where $\operatorname{rank}(dD)_0=3$ but $\det B=0$ and the determinant has zero derivative on the singular surface.** In this last assertion take supports in the open where the displayed rank is three. The proof of the first assertion at $(9,8)$ uses the [full-chart extension theorem](CHART.md). No vanishing on the standalone open $\det B\ne0$ at $(9,8)$ is asserted.

## Support shift

All supports and covers below use equations in finitely many jet coordinates, homogeneous for form scaling and principal weight. Absolute cochains form a bounded-below complex of sheaves of vector spaces, with each term a free module of finite-order differential cochains over the jet functions, allowing direct sums. Derivations extend to all localizations, commute with restrictions and need not preserve the vanishing ideals. On affine opens the augmented localization complex computes supports termwise. On finite covers use its total Čech complex. The exact triangles for nested closed supports therefore apply also in the indicated gradings. Equivalently, compute at finite order in each sheaf operation and adjoin the higher jets freely. The Chevalley–Eilenberg differential raises the required jet order only finitely. No differential on a fixed truncated Lie algebra with translations is needed.

Let a smooth locally closed stratum in an ambient open of the jet space have codimension $c$. Suppose that $s$ of its equations $n_i$ have independent spatial derivatives at the marked point. In other words the $s$ by five matrix whose $(i,j)$ entry is the total derivative of $n_i$ along the $j$th constant translation has rank $s$. These equations have independent differentials on the jet space, since any relation there would imply a relation on the five translations. Locally complete them to a smooth set of $c$ equations. The supported complex starts in cohomological degree
$$
 h\ge c+s.                                                     \tag{1}
$$
To verify this, take support Čech cohomology first. Its unique row is the all-negative Laurent module in the $c$ normals, shifted by $c$. On the chart of a nonzero spatial minor replace the corresponding $s$ translation ghosts by $\zeta_i=d_0n_i$. The localized exterior algebra allows this substitution and $d_0\zeta_i=0$. Set $n_i=\zeta_i=0$ for the selected $s$ pairs, and retain Laurent support in the other $c-s$ equations. Multiplication by
$$
 \zeta_1\cdots\zeta_s[(n_1\cdots n_s)^{-1}]
$$
is a comparison map from this quotient complex to the full Laurent row, increasing vector degree by $s$. The equations and the $\zeta_i$ annihilate the multiplier, and the ideal of these pairs is stable under the differential. This map preserves both gradings. Filter first by the number of other vector ghosts, which never decreases because a vector bracket never contains two translations. At fixed count filter by the sum of excess pole orders in the selected equations minus the number of $\zeta_i$. The terms preserving this quantity are precisely $\zeta_i\partial_{n_i}$ in the selected variables. All other terms at fixed ghost count add a $\zeta_i$ without increasing these pole orders. Each selected variable leaves only its simple pole times its exterior letter. This proves the comparison by reduction of the highest excess, finite on every representative. Smooth formal coordinates may be used in the normal calculation, since finite Laurent orders retain only finitely many Taylor terms. Local coordinates and lifts can also be chosen by successive solution using a nonzero Jacobian minor. The filtrations and comparison themselves are homogeneous.

When $s=c$ and $h=2c$, a class is thus represented in the quotient by a regular function on the stratum, annihilated in particular by the translations tangent to the chosen equations. This follows by setting all positive-order vector ghosts to zero in the degree-one equation. Contraction with such a translation differentiates only the function, even when the tangent direction is chosen in dependence on the jets.

For non-smooth rank conditions one can subdivide the reduced locus into finitely many smooth locally closed strata by taking smooth loci and repeating on their complements. Each is defined at finite jet order, and the prescribed independent equations remain independent in its conormal space. Use (1) on principal charts and all intersections, then Čech and the triangles for successive supports. The ranks, smooth loci and their complements are invariant under both scalings, so these finite covers may use homogeneous principal opens. In particular no assertion of linearity of $d_0$ over functions is required to pass from local bounds to global bounds.

## Rank defects

On a chart $f_{pq}\ne0$ the three components $n=D_N(0)$ in the complementary axes give independent equations of rank two. At a rank-two point choose a volume-one frame with $f=a\,dp\wedge dq$. The relation $\iota_D F=0$ forces the image of $(dD)_0$ into $K$ and $\operatorname{div}D=0$ forces trace zero. In this frame
$$
 (dD)_0=(C\mid B),\qquad C\in\operatorname{Mat}_{3\times 2},\quad
 B\in\mathfrak{sl}_3 .
$$
Every such pair occurs linearly from $F_1$. With $x=(p,q)$ and vertical variables $z$, take the closed vertical two-form $a^{-1}\iota_{Cx+Bz}(dz_1\wedge dz_2\wedge dz_3)$, use a homogeneous vertical primitive and take its full exterior derivative. Only the vertical part contributes to $f\wedge F_1$.

The variety of $3$ by $5$ matrices of rank $r>0$ has codimension $(3-r)(5-r)$, by solving for the complementary block using a nonzero $r$ by $r$ minor. Its conormal matrices have rank at most $3-r$. The trace equation on the last three columns has covector of rank three, hence the same codimension holds after restriction to that hyperplane. For rank zero the codimension inside the hyperplane is 14. In particular the strata of rank at most one have ambient codimension at least $3+8=11$. For $B$ alone the identical argument in $3$ by $3$ matrices gives codimension four at rank one and eight at zero within $\mathfrak{sl}_3$.

For each nonzero spatial direction $v$, the map taking a closed homogeneous two-form of order $j+1$ to its derivative along $v$ is onto the closed homogeneous two-forms of order $j$. Take a homogeneous polynomial primitive of the desired form, integrate its coefficients along $v$ in coordinates with $v$ the first axis and take the full exterior derivative. Differentiation commutes with that derivative. Hence for a set of $m$ equations independent in the highest jets $F_j$, evaluating their spatial derivatives on any fixed nonzero $v$ gives a surjective affine map of $F_{j+1}$ onto $m$ values.

We use one incidence bound. Let $T$ be a $d$-dimensional space of directions fixed by the lower jets. Consider the matrix on $T$ of these $m$ derivatives, with $m\ge d$. The locus where the matrix has rank $k<d$ has codimension at least $m-k$ in the next jets. Indeed incidence with a nonzero kernel line has dimension at most the dimension of the next jets minus $m$ plus $d-1$, while its fiber over rank $k$ has dimension $d-k-1$. For $k=d$ use codimension zero.

When $(dD)_0$ has rank two, the ambient codimension is six. Choose two independent spatial derivatives of the $n_i$, and three independent first-jet rank equations from the complementary block. Restrict the derivatives of these last three equations to $T=\ker(dD)_0$, of dimension three. If the resulting matrix has rank $k$, the additional codimension in $F_2$ is at least $3-k$, and the full spatial rank is at least $2+k$. Thus
$$
 c+s\ge 6+(3-k)+(2+k)=11.                                 \tag{2}
$$

Now suppose $(dD)_0$ has rank three. The equations $n$ then have spatial rank three, and $T=\ker(dD)_0$ is tangent to the formal singular surface $\Sigma=\{D=0\}$. If $B$ has rank one, the ambient codimension is seven. The derivatives of the four independent rank equations for $B$ on $T$ have rank $k$. For $k\ge1$ the shift is at least $7+3+1=11$, while for $k=0$ there are at least four further equations in $F_2$. The case $B=0$ cannot occur since $C$ has only two columns.

When $B$ has rank two, put $g=\det B$. It is a smooth scalar equation in $F_1$ by the trace transversality above. A local lift away from $n=0$ may be used, since its derivatives along $T$ are independent of the lift. Choosing a local frame of $T$, write $g_1,g_2$ for the two spatial derivatives of $g$ along that frame. They are independent in $F_2$, since each nonzero linear combination tests the nonzero covector of $g$ against an onto derivative map. The locus $g_1=g_2=0$ consequently has codimension six in the ambient space. At such a point apply the incidence bound to the two derivatives of $(g_1,g_2)$ on $T$, now varying $F_3$. At matrix rank $k$ this gives
$$
 c+s\ge 6+(2-k)+(3+k)=11 .                                \tag{3}
$$
The frame derivatives or the symmetry of the surface Hessian do not change this estimate. Only the separate surjectivity at each nonzero $v$ was used.

## The transverse determinant divisor

It remains on $\det B=0$ to consider $\operatorname{rank}B=2$ with $d_\Sigma g\ne0$. Here $c=s=4$, using $n$ and $g$. Thus $h\le8$ allows only $h=8$. In the quotient a cocycle is a function $H$ annihilated by translation in the tangent line to the four equations. This line depends at most on $F_2$. Varying the freely chosen $F_{j+1}$ for the highest jet $F_j$ occurring in $H$, for $j\ge2$, the surjectivity above forces all its derivatives in $F_j$ to be zero. This descends to a rational function of $f,F_1$ on $g=0$. The argument holds on intersections of open conditions, by the identity of rational functions in the free next jets.

Fix $f,F_1,F_2$ and a nonzero vector $v$ on that tangent line. For any first-jet variation $W$ with $d_{F_1}g(W)=0$ choose $\delta F_2$ with $\partial_v\delta F_2=W$. Varying $F_2$ along this lift keeps $v$ tangent to the four equations, and the derivative of $g$ on the surface is still nonzero on an Zariski open set of parameter values containing zero. The tangent equation on $H$ then gives $d_{F_1}H(W)=0$. In particular the scaling direction in $F_1$ is tangent because $g$ has degree three in $F_1$. Thus the $F_1$ Euler operator on $H$ is zero. Since the simple pole times its exterior letter has both degrees zero, the principal weight of $H$ is $-w$, inconsistent with 25. This proves vanishing for $h\le8$ on the whole determinant divisor, using (2) and (3) for its smaller strata.

## The invertible part and descent from the full chart

Where $\det B\ne0$, use volume-one linear frames with $f_{pq}\ne0$ and $\det\partial_z D_N\ne0$. Such frames exist by adapting the vertical axes to $K$. A finite subcover suffices since all conditions use finitely many jets. The $n$-equations consume $c+s=6$. At $h=6$ repeat the highest-jet argument with any nonzero tangent to $\Sigma$, now depending only on $F_1$. The coefficient thus depends on $f$ alone and has weight $-w$, impossible. This already treats $w=11$.

At $h=7$, $w=9$, one residual vector ghost remains. Filter by the number of strictly positive Taylor-order vector ghosts as in CHART.md. In horizontal degree zero a linear expression in these ghosts cannot be translation-closed. In graph coordinates each surviving ghost tower consists of independent horizontal derivatives, possibly missing order zero. Differentiation of the highest ghost derivative in a fixed horizontal direction gives an independent next derivative. In horizontal degree one with no positive ghost one has a closed one-form of the two graph derivatives, say
$$
 A\,dp+H\,dq,\qquad \partial_p H=\partial_q A.
$$
Here is a rational primitive valid also on the chart intersections. Use the independent area and potential coefficients in graph coordinates described in CHART.md, holding the graph fixed. Vary all these independent non-graph functions in arbitrary directions. The resulting one-form is linear in the complete, untruncated horizontal jet towers of the variations, and remains closed. For a given tower whose top order is $l$, write its two top derivative symbols as $A_l,H_l$ in momenta $P,Q$. Then $P H_l=Q A_l$. At $l\ge1$ one has $A_l=P J$, $H_l=Q J$ for a polynomial $J$ in the same ring. Subtract the differential of the variation expression with this symbol and continue downward. At order zero the two coefficients vanish by independence of the first derivatives. This constructs a primitive using only rational jet operations and total derivatives on the chart. Finally specialize every variation to its function. This is the derivative of $F\mapsto tF$ at $t=1$, since the graph stays fixed and the omitted constant vertical coefficient is homogeneous as well. The one-form scales with degree nine, so division by nine gives the desired primitive. No undifferentiated graph value enters. The graph-coordinate denominators, including those for any further chart conditions, were already inverted. Thus every intersection has zero cohomology in $h<8$ at $w=9$.

The total Čech spectral sequence of this finite cover now injects the group on the invertible part at $h=8$ into the product of the chart groups since all terms in positive Čech degree and total degree eight vanish. An absolute supported class from the entire rank-two stratum restricts on each of these charts through the **full** chart $f_{pq}\ne0$, before the two determinant inversions. Its restriction to each target chart vanishes by CHART.md. Hence its restriction to the invertible part vanishes. The complementary closed support group in degree eight vanishes by the preceding sections. Exactness for the pair proves the stated global result.

## Relation to ordinary relative cochains

The zero constant form has codimension ten. Its support begins at $h=10$ even before any spatial rank estimate. Thus, the [rank-four contraction](RANK4.md) and the two support triangles give vanishing of the affine absolute cohomology in the same gradings and range.

Ordinary affine relative cohomology with respect to the traceless linear fields also vanishes through those degrees. Indeed write $\mathfrak s$ for formal divergence-free fields, $\mathfrak l=\mathfrak{sl}_5$ for their linear subalgebra and $M_w$ for the ordinary homogeneous form polynomials. Filter ordinary absolute cochains by the number of slots outside $\mathfrak l$. The second page at the fixed principal weight is
$$
 H^p(\mathfrak s,\mathfrak l;M_w)\otimes H^q(\mathfrak l;\mathbb C).
$$
For this identity take first the $\mathfrak l$-cohomology of cochains on the quotient slots. The modules at fixed degree, weight and count are finite dimensional because the negative jet weights are bounded below at fixed count and degree, so all Taylor orders are bounded. The finite-dimensional semisimple Lie algebra cohomology theorem leaves the invariant coefficient space times the cohomology with trivial coefficients. The induced next differential on invariants is the relative differential. Any first nonzero relative degree $p$ survives in row $q=0$, since it has no outgoing higher differential and every incoming differential originates in smaller relative degree. It would give nonzero absolute cohomology in degree $p$. This proves the implication entirely on the polynomial complex, without localizing relative cochains or assuming a general injection of relative into absolute cohomology.
