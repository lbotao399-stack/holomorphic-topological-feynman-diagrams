# Collision integrals for the angular variation

This gives the integration argument used in [the crossing proof](README.md). All coordinates in the proof are ordinary real coordinates, with $z$ and $\bar z$ a complex notation for the last two. We keep $\theta$ in a compact subinterval of $(0,\pi)$ when two lines occur.

## 1. Three kinds of integrals

Use products of the [full two-form](../../individual-bulk/remaining_topologies.md) on differences of points, one $dz$ at every bulk point, and the holomorphic derivatives prescribed at individual Wilson endpoints. Constants, colors and orders are as in [the main proof](README.md). The following observations apply to each fixed ordering.

* For the crossing, integrate over the bulk points and all ordered Wilson parameters. In the angular family allow $d\theta$ in the pullbacks, with line A fixed and line B rotating.
* For a collision on a line with $v$ bulk points and $m$ line points, factor out translation $T$ along the line. Use the positive radius $R$ of the remaining $4v+m-1$ coordinates, and integrate the relative shape at $R=1$. This integration surface is called the link of the collision. One may also allow rotation of the line. Unpaired input slots carry polynomial holomorphic tests. When applying Stokes to this link, retain exactly two ordered inputs.
* For a bulk collision, factor out all four translations. The link is the unit sphere of the $4(v-1)$ remaining coordinates. No line direction enters.

A convenient choice of center is the mean of the line parameters if there are line points, and the full mean for pure bulk. The radius can be the Euclidean norm about this center, including the line parameters relative to their mean. Integrating a link can equivalently be done by wedging with normalized closed constraints selecting the translation and radius. For instance on a line these are $\delta(T)dT\wedge\delta(\log R)d\log R$. Smooth compactly supported densities of total integral one give the same result on a homogeneous invariant form. This convention is useful at proper subcollisions.

Write $K_{ij}$ for an individual propagator with displacement $X_i-X_j$ and $r_{ij}=|X_i-X_j|$. Away from coincidences the total form is closed. Indeed $dK_{ij}$ has a factor $dz_i-dz_j$ by direct differentiation. Every bulk $dz$ is already present, and the line spectral parameters are held constant. Holomorphic derivatives commute with this calculation and holomorphic tests also have zero exterior derivative after wedging. Differentiating $k$ times at the subtracted spectral endpoint of an edge multiplies its two-form by $(k+1)!\,\bar z^k/r^{2k}$.

For Stokes use the auxiliary factor
$$
 W_\eta=\prod_{i<j} w(r_{ij})^\eta,
 \qquad w(r)=\frac{r}{\sqrt{1+r^2}}.
$$
Include **all** pairs of configuration points, even nonedges. At large positive $\eta$ ordinary Stokes is applicable. The adjacent-ordering boundary has zero weight. In the interior the extra differential is
$$
 dW_\eta=\eta W_\eta\sum_{i<j} d\log w(r_{ij}).
$$
Thus adjacent endpoints will enter as radial residues, exactly once. We detail the passage to $\eta=0$ below. On the original integrals there is no need to postulate a renormalized value.

## 2. The estimate at a finite collision

Take a group $S$ of points coalescing at scale $\rho$, using relative coordinates with the above centers. It consists of bulk points alone, or of bulk points and points on one line, or just points on that line. Endpoints on the same line in $S$ have consecutive positions. No group can meet both lines. Denote the number of internal edges by $e$, the sum of the orders of differentiations on those edges by $j$, and the number of relative holomorphic bulk coordinates by $b$. Thus $b=v-1$ in the pure bulk case and $b=v$ on a line. Put $a=e+j-b$.

In the pullback to $d\log\rho$ and shape coordinates the internal two-forms and relative holomorphic differentials have degree $-a$ in $\rho$ and character $-a$ under simultaneous rotation of all relative spectral coordinates $z\mapsto e^{i\phi}z$. Each edge contributes $-1$ to both degrees before differentiation and each relative $dz$ contributes $+1$. The center $dz$ on a bulk collision stays outside. Rotation preserves the line inequalities. All other factors admit expansion in the relative variables when the group is small compared with its distances to the other points. A term of degree $d$ has character at most $d$. In counting $d$ here, include relative differentials, so for example $d(\rho x)$ has degree one. This statement also applies to derivatives of smooth scalar distance cutoffs on exterior pairs, and to their differentials.

After averaging in $\phi$ no negative integer power survives. At integer degree zero only Taylor terms consisting entirely of holomorphic relative coordinates and their differentials survive. On ordinary exterior propagators there are no $dz$ differentials. Consequently only the Taylor coefficients of their scalar and tensor entries in the holomorphic positions are needed, with the differential slots pulled back at the collapsed point. For the extra log differential, a relative $dz$ could occur. The following calculation covers it too.

At this degree the complex tangent vector
$$
 H=\rho\partial_\rho+i\partial_\phi
$$
annihilates all the forms in the product by contraction. On relative horizontal coordinates its weights are $(1,1)$, on $\bar z$ the weight is $2$, and on $z$ it is zero. Thus it annihilates each internal propagator and all surviving external differentials. The radial derivative includes the displacement of a line point relative to the common line center. This calculation still holds in a rotating line family. For an undifferentiated scalar heat factor no contraction is involved. If there are only line points, use $H=\rho\partial_\rho$.

A form of full degree including all relative variables cannot have this nonzero vector in its kernel. Therefore **the averaged integer leading power for a top integral is strictly positive**. This works with smooth top-degree constraints fixing translation and overall radius on a larger link. Their degree-zero coefficients only involve the collapsed outer variables. For a Stokes integral with one additional differential $d\log w(r_{ij})$, the only exception is a pair internal to $S$. In that case
$$
 \iota_H d\log w(r_{ij})=1+O(\rho^2)
$$
at a fixed shape. For the residue it supplies exactly the radial variable. In particular one cannot get two leading logarithms from nested or disjoint proper collisions. At joint integer degree zero the single extra one-form could remove at most one of the two independent vectors of this type from the kernel. These two vectors can be read in the two independent logarithmic scales, using relative rotations of the entire corresponding groups.

This argument also shows that the link integral at degree zero is unchanged by a positive rotation-invariant homogeneous radial gauge. The contraction with the ordinary radial vector equals $-i$ times the contraction with $\partial_\phi$. A change of radial section adds a term containing a rotation-invariant $d\log f$ wedged with that contraction. This term is horizontal under $\partial_\phi$ on a full-dimensional shape and hence zero. Where this rotation vanishes the radial contraction itself is zero. In particular one may use the ordered span where positive, with the endpoint justification in Section 5.

## 3. Simultaneous small distances and the heat prescription

Here are details of uniformity and summation for the preceding local estimates. They also allow replacing the heat kernels by their full radial factors in a top integral.

Insert a smooth dyadic partition in **each pair distance**, with a single term supported away from zero for bounded configurations. For example take differences of consecutive dilates of a smooth nonincreasing function equal to one on $[0,1]$ and zero on $[2,\infty)$. For each nonempty set of distance ranges, group comparable ranges. To see finiteness, order the finitely many dyadic exponents and separate blocks at gaps larger than a fixed constant greater than $4+\log_2(\#\text{points})$. Within a block all differences are bounded by this constant times the number of pairs. At each gap, belonging to the small side is an equivalence relation on points by the triangle inequality. The nontrivial classes are disjoint or nested. For a class use relative positions of its immediate children in units of the class diameter scale. Use the same centers as above, counting the weights of the children. A child containing line points is centered on the line. The other centers have all four coordinates. This is a linear change before rescaling. Shape variables range in bounded sets and all center differences at their own scale are bounded below. The free small parameters are ratios of dyadic scales of a class and its parent. There are only boundedly many choices of offsets within a block. One can sum independently in class scales, since any additional ordering of incomparable classes only restricts the sum.

The independent rotations needed in the estimate can be performed in these coordinates. Rotate all relative spectral differences inside a class, leaving its center fixed. These actions commute over a nested family, and preserve the underlying integration domain, including the order inequalities. Distance partition factors are kept in the integrand. Factors internal to a class are invariant under this class rotation. Exterior factors vary smoothly in the ratio, since their own scaled distances are separated from zero. Cutoff factors give the same Taylor bound as the radial factors. In particular there is no assumption that a shape-dependent partition can simply be omitted before averaging. To apply Taylor on fixed bounded domains, enlarge the child center ranges by fixed small margins. In the resulting domains the separated center distances stay bounded below when any of the small ratios decrease to zero, including after the rotations. The omitted portions have a zero partition factor. Line inequalities between distinct children depend only on their order since the gaps dominate child diameters. Extending any ratio independently to zero preserves this property.

For a regulated heat edge the factor replacing the scalar $r^{-4}$ is
$$
 \int_{a_0}^{a_1} t\, e^{-tr^2}\,dt,
 \qquad 0<a_0<a_1.
$$
On its own scale $R$ all derivatives of fixed order of the rescaled factor are bounded independently of both cutoffs. Substitute $tR^2=u$ and bound the resulting polynomial moments against $e^{-c u}$ for a fixed $c>0$. The same holds after spectral derivatives with their own powers of $R$ extracted. When taking a Taylor expansion in a class ratio, keep its internal radial weights unchanged. Equivalently hold the scaled bounds $a_i R_e^2$ fixed for each edge at its own dyadic scale $R_e$ during all Taylor expansions. They are independent auxiliary parameters with uniform estimates; the actual values may be restored afterwards. For $W_\eta$ factor out each small distance scale to the power $\eta$. The remaining Taylor coefficients are bounded locally uniformly in $\eta$.

Successive Taylor expansions with integral remainders in all the small ratios now give, after averaging, a bound by a constant times the product of the ratios for top forms. In detail expand through the nonpositive integer powers in each variable, with its singular monomial extracted. Negative terms vanish by character, and the constant coefficient of a top form vanishes by $H$. The same equations hold as identities in the remaining ratios and hence on the corresponding Taylor coefficients and remainders. With the extra log differential the bound is the sum of these products with at most one ratio omitted, by the two-vector argument. In both estimates also retain the scale factor
$$
 \prod_S (R_S/R_{\mathrm{parent}(S)})^{\eta\binom{|S|}2}.
$$
At fixed total number of points all geometric sums converge for $\Re\eta>0$, locally uniformly there. Top integrals also converge in a neighborhood of zero after this averaging. This proves analytic continuation of the Stokes identity from the absolutely convergent regime along $\eta>0$. The uniform top bound proves equality at zero with the limit of the heat prescription by dominated convergence on the dyadic pieces, first keeping a finite number and then summing the geometric tails.

For the extra differential multiplied by $\eta$, all pieces with strictly positive powers tend to zero. To extract an exceptional class one may first keep the other ratios bounded away from zero. Indeed, the sum where two ratios are below $2^{-M}$, after multiplication by $\eta>0$, is $O(2^{-M})$ uniformly as $\eta\downarrow0$ by the omitted-ratio bound and $\eta\sum_{k\ge0}2^{-\eta k}=O(1)$. On an isolated small class the radial computation is ordinary Mellin integration,
$$
 \lim_{\eta\downarrow0}\eta\binom{|S|}2
 \int_0^c \rho^{\eta\binom{|S|}2}\,\frac{d\rho}{\rho}=1
 \quad(c>0).
$$
Each internal pair supplies one unit in the sum of logarithmic differentials. Thus this is the whole coefficient, with no dependence on the number of nonedges. It multiplies the link integral of the leading form on the ordered normal shape and the top integral on the collapsed graph, using the holomorphic Taylor coefficients described above. Equivalently, sum the distance partitions before the one remaining radial integral. Derivatives of this sum from Taylor expansion on exterior pairs vanish because the sum is one. The bounds just given permit removing the other-ratio restriction afterwards. This proves factorization including corners, without an independent term on an intersection of faces.

## 4. Large distances

For two transverse lines, keep a fixed origin as anchor when grouping large distances. A block moving far from the origin cannot contain points on both lines with diameter small compared with its distance scale. At each large gap let $b$ moving blocks consist entirely of bulk points and let $p$ other moving blocks contain line points. Write $e_*$ for the edges crossing between distinct blocks, including edges from moving blocks to the bounded part. At this scale each such propagator costs at least one inverse power even as a form, and each moving pure bulk center contributes at most one power via its $dz$. The other $dz$ factors are relative to their centers. All differentials in this count scale with their coordinates, including the $d\theta$ term of a moving endpoint. Internal edge differentials are differences, so common motions cancel. The extra $d\log w$ is bounded on separated rescaled pairs.

Each translating line block of a graph whose components all cross has at least one outgoing edge. Each translating bulk block has at least three. For a single vertex this is trivalence. For $u\ge2$ bulk vertices the [internal form bound](../census.md) is $2e_{\rm int}\le3(u-1)-1$. It follows that
$$
 e_*-b\ \ge\ (b+p)/2>0
$$
at every nontrivial large scale. This gives a geometric bound by the same grouping of distances as before, now also using distances to the origin. In particular the large-distance boundary tends to zero.

Use a common horizontal cutoff on the **Wilson points only** and let bulk points range freely. Omit pure bulk vacuum components from the outset. For fixed bounded Wilson parameters the large-distance estimate above requires only pure bulk translating blocks and is strict. Thus no spectral cutoff is needed. On the compactly supported Wilson variables, the top integral at $\eta=0$ of any one-line component vanishes by rotating its spectral variables about that line. The conclusion holds also in terms with one differentiated Wilson cutoff. The averaging used to pass to zero does not obstruct this change of variables. One may first keep finite heat cutoffs in these top integrals, where the change of variables is literal. Pure bulk vacuum graphs do not enter a resolution of a connected bulk contact. For line contacts the inclusion of components meeting just one line is harmless in the finite Wilson box. Only after summing the local insertions at $\eta=0$ is the Wilson box removed. The remaining terms are ordinary crossing graphs or crossing graphs with a spectral derivative, so the bound displayed above applies. For complete precision one can use cutoffs on the **extreme** line parameters only. Their restriction to a collapsed string is exactly the cutoff of the shorter ordered line, with no multiplicity depending on the size of the string. These horizontal factors are independent of all relative spectral coordinates. They give no holomorphic Taylor terms in a residue.

## 5. Passing to a span or an edge gauge

For the link integrals used explicitly, the graph is connected and either the ordered Wilson span or a selected pair distance $g$ is a convenient radius. They are positive off lower-dimensional coincidences. Change the radial gauge there using Section 2. Insert heat cutoffs on this section before integrating. On the compact spherical section these multiply the old form by scalar heat factors with distances $r_e/g$. On a dyadic piece $g$ has a fixed scale $R_g$. The scaled bounds for edge $e$ are now $a_i R_e^2/R_g^2$. The normalized $g/R_g$ is bounded away from zero, is rotation invariant at its own scale, and is smooth under Taylor expansion in any smaller separated ratio. This applies to the span since it is a single pair distance on a fixed ordering. The proof of Section 3 therefore holds uniformly in the heat cutoffs. In particular, pieces with vanishing relative span or selected distance have a geometric tail, without a mass at zero. At fixed positive compact heat cutoffs the changed section has absolutely convergent connected integrals because the sum of the squared edge lengths controls all relative coordinates. One can then use full-space Gaussian convolution at an unmarked vertex, or integrate the link at span one, and finally remove the heat cutoffs.

For the application to a differentiated link, a derivative of an exterior radial regulator may appear in the Taylor coefficient when the class is collapsed. Terms from differentiating $W_\eta$ carry an additional $\eta$ and vanish after taking the simple radial residue. Equivalently extract the residue first with all other scales separated and then remove the separation by the uniform double-tail estimate of Section 3. All surviving derivatives on the exterior kernels are ordinary holomorphic derivatives of the full propagators.
