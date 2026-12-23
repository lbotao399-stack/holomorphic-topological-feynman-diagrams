# Removal of the regular common-factor quadratic locus at seventh order

Use the [regular cubic locus](common.md) $\mathcal C$, with its ambient open $\mathcal U$. At order seven the restriction from global simultaneous support is zero:
$$
       H^{23}_{f,A}(E(5|10))_{55}
               \longrightarrow H^{23}_{f,A}(\mathcal U)_{55}
                   \quad=\quad\text{zero map}.                  \tag{1}
$$
Consequently the supported classes with $F_2$ outside $\mathcal U$ surject onto the global simultaneous support in this bidegree by the exact sequence of supports. The same removal therefore holds in the ordinary image. This allows arbitrary Taylor jets, including the linear vector fields. It does not settle the other components or the singular cubics. For every odd $T\ge11$ the proof excludes the leading contributions from linear primitive degree $l\ge T-8$ in the associated graded of global restriction.

## The affine test over moving lines

Let $W$ denote the five-dimensional space of covectors. On $\mathbb P(W)$ let $L$ be the tautological line, with local generator $z$. At Taylor order $j$ take the vector bundle
$$
                C_j=L\otimes(\operatorname{Sym}^{j+1}W/L^{j+1}).
$$
Its elements are the forms $dz\wedge dV_{j+1}$ with $V_{j+1}$ homogeneous of spatial degree $j+1$. In this test the vector field is affine, and
$$
         X(Z)=\tau+\omega Z,\qquad
         F=dz\wedge d\Big(\sum_{j\ge0} V_{j+1}\Big).
$$
These expressions commute with the differential by the affine action on the form and the line. All such forms square to zero. The support at $f=A=0$ pulls back exactly to the origins of $C_0,C_1$, of ranks four and fourteen. Use the Laurent module in those coordinates with support shift eighteen. There is no regularity requirement on $R=V_3$ in this global test. On the regular open, the test restricts to the preimage of $\mathcal C$.

Here are the details of detection and filtration. First use the translation differential on the bundle of Laurent modules. It acts on the fibres over the line. In the signed count outside $C_2$ the first term takes the first form to the derivative of the second. Under the differential pairing let $p$ be the vector dual to $V_1$, and $r$ the symmetric contravariant tensor dual to $V_2$, separating their line factors. In a frame they satisfy
$$
               z(p)=0,\qquad r(z,z)=0.
$$
At fixed $z$ the translation complex at this step is the cochain Koszul complex of the five entries
$$
                        r\mathbin{\lrcorner}R=0 .                \tag{2}
$$
Here the contraction of the cubic by the symmetric tensor is a covector. Fixed nonzero overall constants in the Taylor derivative have no effect on the ideal. The equation is well defined modulo $z^3$ by $r(z,z)=0$. For any nonzero $r$ its rank in $R$ is five. Indeed the dual map multiplies a vector by the nonzero quadratic tensor $r$ in the symmetric algebra. At $r=0$ the codimension is fourteen. Thus this is a regular sequence, and the quotient is a domain locally in frames, by the same complete-intersection argument as [the two-scalar test](image.md#why-the-test-uses-polynomials). In particular restriction to the regular cubics is injective on these quotient sheaves and on their global sections.

All other translations increase the count. The filtration is finite at fixed degree and weight by $P-3d$, and the Koszul cohomology occurs only at translation count five. Thus the translation cohomology sheaf is concentrated in degree five, with associated graded the polynomial quotient (2) times the corresponding determinant lines. In derived sections, degree five is its space of global sections. Their induced filtration embeds on associated graded in the global sections of these quotient sheaves, by left exactness. This suffices even though the space of lines is projective.

To separate the linear ghosts one can choose the affine bundle of complements to the hyperplane $z=0$ inside the spatial vector space. The total space is the affine variety of rank-one idempotents. Include the vertical de Rham differential of the bundle. Translations act trivially on the line and complement. The polynomial affine-fibre de Rham comparison in local frames, including on overlaps, computes the above derived sections. The full differential adds the diagonal $\mathfrak{sl}_5$ differential, so its cohomology splits as the linear primitive algebra times invariant horizontal cohomology, by rationality as in [the polynomial test](image.md#why-the-test-uses-polynomials). The same comparison is natural on restriction to the regular cubics, where the base of the line and cubic is affine by [the barycentre construction](common.md#geometry-of-the-open). Horizontal degrees other than five therefore have zero restriction. Within degree five the restriction is strict for the finite count filtrations by the injection just proved. Equivalently one can filter the horizontal cohomology sheaf first and restrict each leading global section.

On the regular open the map from the original supported calculation to this test is injective on the associated graded after taking the linear differential. Indeed the first eighteen directions are exactly $K_0,K_1$ in [the supported comparison](common.md#comparison-with-supported-cochains). The same thirty-two-coordinate descent pairs the other directions with vector letters. At the linear step, (2) is the quotient by the five translation variations of the first form. At each order $j\ge3$ the map $C_j\to S_j$ is surjective since the component $du\wedge dR$ in a variation can be removed by a divergence-free vector with prescribed $z$ component. Thus function pullback is injective. The calculation agrees on chart intersections, and the regular base is affine. On both sides the next differential on these surviving terms is the linear Lie algebra differential, with no later changes. This follows on the source by its explicit affine model, and on the test by the translation volume and invariant lifts. Therefore a nonzero class in the image of global restriction would have a nonzero leading term in this test. Its dependence on the higher tests factors through the $S_j$ at that step.

## The line degree

Let $b,a$ denote the pole excesses in $C_0,C_1$. Denote the polynomial degrees in $R$ and the higher $V_{j+1}$ by $h,n_j$, with $n=\sum_{j\ge3}n_j$. At linear primitive degree $l$ and translation count five the two degrees are
$$
      d=5+l-a-b+h+n,\qquad
      P=-20+b-a+3h+\sum_{j\ge3}(2j-1)n_j.                         \tag{3}
$$
The simple Laurent determinant line is $\det C_0\otimes\det C_1=L^{15}$, since $\det C_0=L^{4-1}$ and $\det C_1=L^{14-2}$ in a fixed volume. In detail the Laurent residue transforms as the determinant of the vector space of coordinates being supported, while each excess pole carries one further copy of that vector space. The positive polynomial slots have the dual line factors. Thus after passing to the raw tensor arguments $p,r,R,V_{j+1}$ the value is a section of
$$
                  L^{15+b+a-h-n}=\mathcal O(T-8-l)
                       \qquad (d=T+12).                        \tag{4}
$$
The splitting into the separate degrees in (3) is available on the leading quotient since the five equations are homogeneous in these degrees.

Fix arbitrary raw higher tensors, generic $p,r$ and a cubic $R$ satisfying (2). When $z$ moves, the allowed lines form the projective quadric
$$
            \{[z]\in\mathbb P(W):\; z(p)=r(z,z)=0\}.
$$
For generic data this is a smooth quadric surface. Negative degree in (4) gives zero. At degree zero the value is independent of the line. This is an identity of regular sections on the incidence space, because the polynomial quotient is a domain. In particular the invariance under replacing $R$ by $R+z^3$ for one allowed line now holds with **every** allowed line, independently of the line used to evaluate the coefficient. All these statements are about the polynomial leading section constructed on the entire space of cubics. Regularity would not follow from a calculation only on the open $\mathcal C$.

## Vanishing also at line degree zero

Suppose first that some higher input of order $j\ge3$ occurs. Polarize and let $T_j$ be the linear functional on its raw potential, of spatial degree $j+1$. On the regular open it annihilates the variation
$$
                            YR
$$
for every divergence-free homogeneous vector of order $j-1$ satisfying $Yz=0$. This is the Lie derivative of the form with its fixed factor. The identity extends over the incidence space by the domain property. To see this with varying $Y$, the conditions on $Y$ form a constant-rank subbundle over the line, by transitivity on lines.

Line independence now implies this annihilation for every divergence-free vector $Y$ of order $j-1$. Indeed such vectors are spanned by $w\,\ell(Z)^{j-1}$ with $\ell(w)=0$. A functional annihilating all these has polynomial value on $\ell$ proportional to $\ell$ itself, hence is a polynomial multiple of $\ell$ by relative primality of the coordinate functions. This is precisely a divergence functional. For each such vector choose an allowed $z$ also killing $w$, which exists since the common annihilator of $p,w$ has dimension at least three and the ground field is complex.

By the invariance under $R\mapsto R+z^3$, the same $T_j$ annihilates $Y(z^3)$ for every allowed $z$ and every divergence-free $Y$. One can prescribe $Yz$ arbitrarily at its order by compensating its divergence with an integral along another axis. Hence $T_j$ kills all multiples of $z^2$ for every allowed $z$. In coordinates $(t,x)$ with $p=(1,0)$, these squares span the quadrics traceless for the restriction of $r$ on the four horizontal covectors. Indeed a quadratic form vanishing on that null cone is a multiple of its equation. Their ideal contains every cubic in the four $x$ coordinates. In an orthogonal basis it contains the mixed products and the differences of squares, and $x_i^3=x_i(x_i^2-x_j^2)+x_i x_j^2$ for $i\ne j$. Thus $T_j$ factors through the Taylor polynomial through order two at $p$ on $t=1$.

For generic $R$ obeying (2) one has $R(p)\ne0$. This is possible since $p^3$ is not a multiple of the nondegenerate $r$. The variations $YR$ give all these Taylor polynomials. For a homogeneous horizontal polynomial $G_e$ of degree $e=0,1,2$, use
$$
   Yt=t^{j-1-e}G_e,\qquad
   Yx=-\frac{j-1-e}{4+e}\,t^{j-2-e}G_e\,x ,
$$
omitting the second term if its numerator is zero. The divergence vanishes. At $t=1$ the first horizontal degree of $YR$ is $e$, with coefficient $3R(p)G_e$. This triangular calculation is surjective, proving $T_j=0$.

It remains to exclude $n=0$. For generic fixed $r$, the span of the allowed $z^3$ is exactly the space of cubics $S$ with $r\mathbin{\lrcorner}S=p\mathbin{\lrcorner}S=0$. Indeed the homogeneous ideal of the smooth quadric surface is generated by $p,r$, so the two spaces have the same annihilator in degree three. Invariance under all these translations makes the coefficient depend on $R$ only through the quadratic $B=p\mathbin{\lrcorner}R$, with $r\mathbin{\lrcorner}B=0$.

This dependence introduces no pole in $p$. Here are details of the descent. Fix nondegenerate $r$ and vary $p\ne0$. The equation $r(z,z)=0$ cuts a relative quadric in the projective three-space bundle $z(p)=0$. The ideal sequence has first term $\mathcal O(-2)$, whose direct image and first higher direct image are zero. Therefore regular scalar functions on the relative quadric descend to the base, including the pairs for which the restriction of $r$ degenerates. This applies with the independent $R$ variables satisfying (2). The linear map $R\mapsto p\mathbin{\lrcorner}R$ from this space onto the $r$-traceless quadrics is surjective for every $p\ne0$. Dually $pD=r w$ for a quadratic $D$ and vector $w$ forces $D$ proportional to $r$ by unique factorization. The maps thus split locally over $p\ne0$. The dependence just proved on generic fibres extends over these local splittings by density. We now have a regular function of $p,B$ with $p\ne0$, of degree $b-h$ in $p$ at fixed $B$. It extends over $p=0$ since the omitted linear space has codimension five. But (3) with $n=0$ and $l=T-8$ gives
$$
                           h-b=15+a>0 .
$$
The negative homogeneous degree is impossible. This finishes the line-degree-zero case.

At seventh order $T=11$. The absolute calculation has only odd $l$ in the required degree since the passive Laurent shift is thirteen. Every odd primitive degree of $\mathfrak{sl}_5$ is at least three. Thus (4) has degree at most zero throughout. By the finite filtration and detection argument this proves (1).

Run `python3 -IB common.py | cmp - common.log` here. The [integer checks](common.py) compute the independent ranks of the wedge and vector maps through order five, all sixteen critical points in the displayed example, the spans of the null squares and cubes, and the line degrees. The proofs above use the full Taylor spaces.
