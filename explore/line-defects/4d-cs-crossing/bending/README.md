# The straight defining crossing from a translated bend

Consider the vacuum-normalized crossing on $\mathbb R^2\times\mathbb C$ in the [straight-line conventions](../README.md), with two copies of the defining representation of $\mathfrak{sl}_N$, $N\ge2$. Use the [linear quantum jet coupling](../fourth/variation/higher.md) with zero common translation. All identities below are coefficientwise at nonzero spectral separation. No convergence in the coupling is required.

**Theorem.** For $z=z_A-z_B$, at every transverse angle $0<\theta<\pi$, set
$$
 u=z-\frac{N\hbar}{2\pi}\theta .
$$
With $I$ the identity and $P$ exchange, the sum of the original ordered diagrams with this quantum coupling is
$$
 R(z,\theta)=A(u)\left(I+\frac{\hbar}{u}P\right),\qquad
 A(\infty)=1,\qquad
 \prod_{j=0}^{N-1}A(u+j\hbar)=\frac{u+(N-1)\hbar}{u+N\hbar}.
$$
The scalar equation determines every coefficient. We derive both the tensor ratio and the scalar equation by translating a smooth curve in two orientations. In particular the [determinant comparison](../fusion.md) follows without assuming a determinant vertex. The Yang–Baxter equation is also a consequence.

The proof concerns the homogeneous defining coupling, order by order with the full exterior propagator and its heat prescription. It does not evaluate every ordered chamber individually, or replace the quantum coupling by the ordinary exponential. No assertion about arbitrary representations is needed.

## 1. Spectral shifts along an embedded curve

Write $\kappa=N\hbar/(2\pi)$. Let $E$ be the linear jet map of the [all-order line calculation](../fourth/variation/higher.md). The two facts used about a group of points collapsing on a straight line are the vanishing of the two-input operation $B(E)$, and the identity for the one-input angular operation
$$
 D(E)=\kappa E\circ\partial_z.
$$
The same two identities hold after a common constant formal shift of the jet coordinate. These facts are local identities on holomorphic test jets, prior to any use of crossing or inversion relations.

For a smooth oriented curve in a smooth family let $s$ be arclength and $t$ the family parameter. Choose a continuous real tangent angle $\beta(s,t)$ including its lift. At each ordered slot on that curve use
$$
 E_{\beta}=E\circ\exp(-\kappa\beta\partial_z).
$$
This exponential is expanded as jets at a **fixed** spectral coordinate. No displacement of the antiholomorphic coordinate is made. On a horizontal line oriented to the right the angle is zero. In the application the second curve is a vertical translate of a fixed smooth graph with two straight ends. At fixed order the added coefficients and all their needed derivatives are bounded. Take an arbitrary bounded interval of translation parameters.

Here is the extension of the [collision argument](../fourth/variation/limits.md) to this family. On compact portions a short subarc has Euclidean length comparable to its parameter interval, uniformly with derivatives of the rescaled parametrization. Use the parameter mean $S$ as line center. With scale $\rho$, relative parameter $v$, horizontal unit tangent $T$ and positive quarter-turn normal $T^\perp$, the relative position and differential of a line point start with
$$
 \rho v T,\qquad T\,d(\rho v)+\rho v T^\perp d\beta(S,t).
$$
The errors are of order $\rho^2$ in the basis using $d\log\rho$, including for the $dS,dt$ slots. Take relative bulk coordinates about the same moving point. Common translations cancel in every internal difference. Thus the leading forms are precisely the straight forms pulled back by the center and tangent maps. The line-parameter inequalities have the same ordered domains. With the present graphs of bounded slope, chord and arclength distances are comparable globally.

For each cluster the relative spectral rotation acts only on relative bulk coordinates. The internal radial power equals the spectral charge in the convention of [the finite-collision estimate](../fourth/variation/limits.md#2-the-estimate-at-a-finite-collision). In other words an integer power $\rho^{-a}$ there has character $-a$. Extra Taylor powers coming from curvature, variation of a jet coefficient along the string, or a differentiated scalar cutoff in horizontal coordinates have zero extra spectral charge. They cannot occur in a degree-zero residue. For a nested cluster expand its **differences** about its own center. The normalized arc between two parameters is the integral of the unit tangent between them, so its smooth bounds do not involve inverse ratios of child to parent sizes. The dyadic Taylor estimates, including the single omitted ratio for a log differential, apply at each scale. The change of the tangent at a cluster center must be retained as the full one-form $d\beta$, even when it has a component in $dS$. The leading internal form still has at most one such differential. Consequently the two possible line faces are the same two- and one-input links. Bulk faces are unchanged.

Apply Stokes with the all-pairs regulator and with compact cutoffs on the extreme line parameters. The change of the coefficient at a slot in the exterior product contributes
$$
 d E_{\beta}=-d\beta\,\kappa E_{\beta}\circ\partial_z .
$$
With the one-form first, sewing the one-input link at the same slot contributes $+d\beta\,D(E_{\beta})$. Indeed the [flag permutation](../fourth/variation/signs.md#sewing-a-line-face) is independent of the preceding slots for one input. Replacing the independent angle differential by its pullback commutes with this exterior identity before the remaining top-degree component is taken. This cancels both components of the derivative, including the component along the curve. The two-input link vanishes by the constant-shift identity at the center. This treats endpoint coincidences and the variation of *all* terms of the jet coupling. In a graph with one derivative of a coefficient already present the top-integral estimate applies directly, so it needs no further face term.

At bounded Wilson parameters, pure bulk infinity has strictly positive decay as in the straight problem. At removal of the Wilson box the estimate in Section 2 below applies also with the derivative of the box cutoff. The local sewing uses the shorter string with the same extreme cutoffs. One can use a single cutoff per line depending smoothly on the scaled first and last parameters, with the same rule if these coincide. After removal the full two-line answer is independent of the translation parameter.

## 2. The two limits of a rounded V

Take the first line horizontal. Let $f$ be the convolution of $|s|$ on the real axis with a smooth even probability density supported on $[-1,1]$. Thus $f$ is smooth, has slope bounded by one and equals $|s|$ for $|s|>1$. In this section $s$ denotes the horizontal coordinate, which is uniformly comparable to arclength. Take the second curve to be
$$
 (s,f(s)-t).
$$
Its orientation will be chosen both ways. For $t\to-\infty$ the answer tends to $I$. For $t\to+\infty$ it factors into the two straight crossings at $s=-t,t$, with the Wilson order on **each** line retained.

We give the estimates proving these statements. A component means a connected component of the propagator graph, omitting Wilson order constraints. Omit pure bulk vacuum components. A component attached only to one line vanishes on integration at fixed Wilson parameters by rotation of its bulk spectral variables about that line. With $v$ bulk vertices and $m>0$ endpoints its character is $-(v+m)/2-j$ where $j$ is its total jet order. This is strictly negative. The assertion holds first at finite heat cutoffs and also for one varying horizontal parameter or a derivative of a horizontal cutoff. In passing through Stokes, retain these components in a finite Wilson box until the contact sums have canceled. At removal of the pair regulator one can apply the rotation separately to each component. Hence only components meeting both curves are required for the two limits.

For such a connected component, decompose **its own** pair distances into dyadic scales. The order indicators for other components depend only on Wilson parameters. They do not affect the small-scale rotations. They can be bounded by one after these rotations, since they are independent of all bulk spectral variables. If several points of the same component on a curve are in a short arc their relative ordering inside the component is retained. At small distances the estimate of Section 1 is uniform in the vertical shift. The fixed nonzero spectral difference keeps the two lines out of any sufficiently small common cluster. Choose the base unit of length smaller than that difference.

At a larger dyadic scale $R$, group the points whose relative distances are small compared with $R$ into children of a common block. Use the bounded offsets between scales of comparable distances as in the [dyadic proof](../fourth/variation/limits.md#3-simultaneous-small-distances-and-the-heat-prescription). The following count also describes what happens at a cut between two such scales. A small block that meets both lines has its horizontal location pinned to within a constant times its own diameter of one of the two candidate intersection positions. Indeed $|f(s)-t|\le C r$ at diameter $r$ gives $||s|-t|\le C r+1$, with only two choices of sign. This holds for $r$ above the fixed base unit, with a constant independent of $t$. A mixed block thus has no freely translating center on larger scales. A block on one line has one free center parameter, a pure bulk block four. The whole component has a pinned center. These bounds work on any fixed choice of the two rays, and on the bounded rounding interval. A cluster lying on both rays of the same curve has no extra free translation. The horizontal coordinate of every curve point can be used globally as its parameter.

For precision, in a large-scale hierarchy choose a representative center from each block, preferring a mixed child if there is one, then a line point for a block with line points. A mixed center with no mixed child has horizontal range of length at most $C r$ at its own scale $r$ by the preceding estimate. One can sum over the two possible windows. For centers of the same line use differences from the representative when available. For free bulk centers use vector differences. Consequently when enlarging a gap in the hierarchy by a factor $L$, a translating bulk block supplies four powers of $L$ from its free integration coordinates, a one-line block supplies one and a mixed block supplies none. Equivalently count the powers of the pulled-back differentials under these rescalings. Internal differences within a translated block are unchanged for a straight ray. At a rounding interval the following refinement makes the same estimate valid. Split curve parameters into the two affine ends and the compact transition. Any block meeting the transition can use that point as a pinned center at large scales, with bounded range independent of $t$. A block meeting both affine ends has its center within a constant times its own diameter of the tip and can likewise be pinned. Internal differentials in a free block are then differences on a single affine ray or free bulk differences. The partition into the affine and bounded portions is needed only for integration bounds, so introduces no Stokes faces.

Let $b$ count translating pure bulk blocks, $p$ translating single-line blocks, and $e_*$ the edges between blocks across the gap. Each edge across the gap contributes at most $L^{-1}$ as a two-form, since its coefficient costs three inverse powers, and its two differentials contribute at most two positive powers. A holomorphic derivative only improves this bound. Only the $b$ moving bulk centers can supply a positive power each through a $dz$ factor. A nontrivial translating single-line block has at least one outgoing edge by connectedness, including when it consists of a single point. A pure bulk block has at least three, by trivalence and the [internal exterior bound](../fourth/census.md). Thus
$$
 e_*-b\ \ge\ (b+p)/2.
$$
If $b=p=0$ at a nontrivial cut, there is still at least one crossing edge. This proves strict geometric decay at every large gap including those separating two pinned blocks. In this count simultaneous vertical motion of the second line supplies bounded displacements, and a differentiated extreme cutoff is bounded as a scaled form on its support. For translations over a fixed compact interval the same argument therefore removes the Wilson boundary. The estimates on small clusters can be taken before this count. Away from internal small differences the rescaled coefficients and their derivatives on the small units are bounded uniformly. At fixed positions of the free centers, the heat factors obey the same rescaled bounds. All estimates are on the averaged integrals, with summable bounds independent of $t$ for the fixed-parameter answer.

Use smooth dyadic pair partitions throughout, retaining complete pieces up to a chosen largest dyadic scale. In this sense components of diameter above a fixed threshold have a tail tending to zero uniformly in $t$. At bounded diameter no mixed component remains as $t\to-\infty$. As $t\to+\infty$ every such component belongs to exactly one straight neighborhood. Translation there gives the corresponding original straight integral. Between neighborhoods the order indicators on each line are eventually constant. Inside each neighborhood they are exactly the original ones. A graph with components in both neighborhoods is the ordered concatenation of two diagrams. Labeling vertices then cancelling the choices of the two label sets against the factorial denominators gives product multiplicities, also for repeated components. The signs multiply because the permutations of the Wilson flags and their integration slots agree, and the bulk vertex volumes are even. Equivalently, moving the bulk triples of one diagram past the second's Wilson flags gives $(-1)^{v_1m_2}$, cancelled by the factor $(-1)^{v_1v_2}$ from the bulk sign since $m_2+v_2$ is even. Taking the diameter threshold to infinity proves the factorization.

## 3. Inversion and reversal of order

Write $R_0(z)$ for the integration constant from [angular transport](../fourth/variation/higher.md), so $R(z,\theta)=R_0(z-\kappa\theta)$. This constant is defined by formal translation from any positive transverse angle. It does not require a configuration integral on coincident parallel lines.

For relative tangent angle $\delta=2\pi m+\theta$ with $0<\theta<\pi$, the slot shifts on the two straight pieces replace $z$ by $z+\kappa\delta$. The local matrix is therefore $R_0(z+mN\hbar)$. For $\delta=2\pi m-\theta$ it is $R_0(-z-mN\hbar)$. Indeed reflect the horizontal plane in the first line for the negative crossing **before** introducing the shifts. Each propagator and each bulk volume changes sign, while increasing parameters stay increasing. With $e$ edges, $v$ bulk vertices and total jet order $j$, the coupling order is $e-v+j$. The unshifted jet coupling is even, so the sign $(-1)^{e+v}$ equals the order sign. By homogeneity this sends $z$ to $-z$. Now apply the formal shifts. Translation of the integral by jets can also be checked at finite heat cutoffs, differentiating the product at every slot on a straight piece. The differentiated estimates in the [heat comparison](../fourth/variation/limits.md) apply for each fixed derivative order, locally uniformly at separated spectral parameters. The resulting derivatives agree with derivatives of the limit, for instance by testing against compactly supported smooth functions of the spectral parameters and integrating by parts.

Orient the second graph first in increasing horizontal coordinate. The two crossings have angles $-\pi/4$ and $\pi/4$ in the order seen by **both** lines. The two limits of the translation family give
$$
 R_0(-z)R_0(z)=I.
$$
Reverse the second graph, taking the continuous tangent lift $\pi+\arctan f'(s)$. In increasing first-line order the two angles are now $3\pi/4$ and $5\pi/4$. The crossing words are in opposite orders on the two lines. Taking the transpose on just the second tensor factor, denoted by $t_2$, converts this ordered contraction into a product. Indeed a summand $ac\otimes db$ becomes $(a\otimes b^{\mathsf T})(c\otimes d^{\mathsf T})$. Thus
$$
 R_0(z)^{t_2}R_0(-z-N\hbar)^{t_2}=I.
$$
Reversing a convention for which end of a word acts first reverses the displayed product as a whole. Both equations are unchanged because the respective matrices commute in each display.

## 4. Unique solution and the two external consistency equations

Equivariance gives $R_0(z)=A(z)(I+U(z)P)$ since the symmetric and alternating tensors are irreducible and inequivalent. The two scalar series depend on $\hbar/z$ by spectral rotation and dilation. The single exchange fixes $A(\infty)=1$ and $[\hbar]U(z)=1/z$. On matrix units
$$
 P=\sum_{i,j}E_{ij}\otimes E_{ji},\quad
 P^{t_2}=\sum_{i,j}E_{ij}\otimes E_{ij},\quad
 P^2=I,\qquad (P^{t_2})^2=NP^{t_2}.
$$
Equating coefficients of $I$ and the remaining matrix in each product gives
$$
\begin{aligned}
 U(-z)&=-U(z),&
 A(z)A(-z)(1-U(z)^2)&=1,\\
 U(z)+U(-z-N\hbar)+NU(z)U(-z-N\hbar)&=0,&
 A(z)A(-z-N\hbar)&=1 .
\end{aligned}
$$
Inverting the formal Laurent series gives
$$
 \frac1{U(z+N\hbar)}=\frac1{U(z)}+N .
$$
Subtract $z/\hbar$. A formal power series in $\hbar/z$ invariant under $z\mapsto z+N\hbar$ is constant. Its first nonconstant term of degree $j$ would give a nonzero difference at degree $j+1$ with multiplier $-Nj$. Oddness kills the constant. This proves $U(z)=\hbar/z$.

Use the second scalar identity in the first at $z+N\hbar$. The result is
$$
 \frac{A(z+N\hbar)}{A(z)}
 =\frac{(z+N\hbar)^2}{(z+(N-1)\hbar)(z+(N+1)\hbar)}.
$$
The product $\prod_{j=0}^{N-1}A(z+j\hbar)$ and the rational function $(z+(N-1)\hbar)/(z+N\hbar)$ have the same ratio under the **single** step $z\mapsto z+\hbar$. Their quotient is therefore constant by the same argument, and is one at infinity. This proves the determinant equation with its spacing fixed. For the Yang–Baxter identity insert the resulting matrices on factors $12,13,23$ with shifted spectral differences $u,u+v,v$. The scalars agree in either order. In the permutation algebra the cubic products coincide, and the quadratic coefficient of the difference vanishes by
$$
 \frac1{uv}=\frac1{u(u+v)}+\frac1{(u+v)v}.
$$
Thus the ordered triple equation holds whenever the lifted angles are consistent and the three unshifted spectral differences are nonzero.

## 5. Several straight lines and the triple crossing

The factorization also determines the original integrated answer for any fixed finite number of straight defining lines with distinct spectral coordinates and pairwise nonparallel tangents. Choose a common horizontal direction along which all their oriented tangents have positive component, and use tangent lifts in the corresponding interval of width $\pi$. This statement concerns orientations admitting that choice. Take increasing slopes, and write $z_i$ for the fixed spectral parameters. Each positive pair $i<j$ has angle $\theta_{ij}=\beta_j-\beta_i$ and matrix $R(z_i-z_j,\theta_{ij})$.

**Product formula.** Give each line a generic vertical offset, so no three meet in the horizontal plane. Multiply the pair matrices in order of increasing horizontal crossing coordinate, with all unchanged factors acting by the identity. Use the same order convention on every line. The product gives the sum of the original diagrams including connected diagrams meeting more than two lines. It is unchanged by offsets and also applies to the original configuration with coincident horizontal crossings. No multi-line contact is inserted.

Indeed first translate the lines at fixed tangents. The one-input link has zero angle differential, and the two-input link vanishes by the jet identity. The Stokes estimates of Sections 1 and 2 hold with the minimum pairwise spectral separation and the minimum absolute sine of a pair angle fixed. A cluster meeting two lines is pinned within a constant times its scale of their horizontal intersection. There are finitely many possible pairs. All estimates are uniform over translating the offsets, including equality of horizontal crossing locations. Now multiply the chosen generic offsets simultaneously by a large number. Any component of bounded diameter must be near a single pair crossing. A component meeting at least three lines has diameter tending to infinity and disappears in this limit. Smooth dyadic truncation and the same multiplicity and order argument as in Section 2 give the claimed product. Multiplication of separated pair matrices uses the **original** jet couplings, with no angular correction along a straight line. Equal horizontal coordinates for two different pairs can occur only for disjoint lines in the generic configuration, and those factors commute.

For three lines write their equations as $y=m_i x+b_i$ with $m_1<m_2<m_3$ and take offsets $(0,t,0)$. In this paragraph $x,y$ are the horizontal plane coordinates. The three crossings have abscissae
$$
 -t/(m_2-m_1),\qquad 0,\qquad t/(m_3-m_2)
$$
in pair order $12,13,23$. Taking opposite signs of $t$ gives both words of the Yang–Baxter identity directly from the diagrams, including their scalars. At the original concurrent configuration, the formula includes the interactions with bulk vertices. Individual connected contributions at finite offsets need not vanish.

## 6. Exact coefficients

Let $l_n$ and $a_n$ be the coefficients of $(\hbar/u)^n$ in $\log A(u)$ and $A(u)$ respectively, with $a_0=1$. Taking the logarithm of the determinant equation and then differentiating the exponential gives the finite recursions
$$
\begin{aligned}
 Nl_n&=\frac{(-1)^{n+1}}n\big((N-1)^n-N^n\big)
   -\sum_{k=1}^{n-1}(-1)^{n-k}\binom{n-1}{k-1}l_k
     \sum_{j=0}^{N-1}j^{n-k},\\
 na_n&=\sum_{k=1}^n k l_k a_{n-k}.
\end{aligned}
$$
In particular, after the [four lower orders](../fourth/variation/variation.json),
$$
\begin{aligned}
 a_4&=\frac{13N^4+10N^2+1}{24N^4},\\
 a_5&=\frac{4N^8-30N^6-73N^4-20N^2-1}{120N^5},\\
 a_6&=\frac{-14N^8+425N^6+273N^4+35N^2+1}{720N^6}.
\end{aligned}
$$
For every $n\ge1$ the full coefficient, including the angular shift, is
$$
 z^n[\hbar^n]R(z,\theta)=
 \sum_{k=1}^n\binom{n-1}{k-1}\left(\frac{N\theta}{2\pi}\right)^{n-k}
 (a_k I + a_{k-1}P).
$$
Thus at zero formal angle the fifth and sixth coefficients are $a_5 I+a_4P$ and $a_6 I+a_5P$. The same finite sum gives the previously undetermined perpendicular terms by setting $\theta=\pi/2$.

At rank two and a right angle, $u=z-\hbar/2$. The crossing identity gives $A(-z-\hbar/2)=1/A(u-\hbar)$. The two-factor determinant equation at $u-\hbar$ then gives $A(-z-\hbar/2)=(u+\hbar)A(u)/u$. Hence the exchange coefficient is odd in $z$ and the identity coefficient plus half the exchange coefficient is even. Every even order is scalar and every odd order is a multiple of $P-I/2$.

Independent calculations check the [curved and three-line limits](../../../../notes/reviews/2026-12-13-bend-limits.md), the [sewing signs and both return products](../../../../notes/reviews/2026-12-13-bend-signs.md) and the [formal scalar through order 160](../../../../notes/reviews/2026-12-13-bending-scalar.md).

[Symbolic computation](crossing.py) · [Exact outputs](crossing.json)

~~~sh
python -B crossing.py | cmp - crossing.json
~~~
