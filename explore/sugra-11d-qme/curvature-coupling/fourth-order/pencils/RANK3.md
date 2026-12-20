# Support over the rank-three restriction

Use the associated graded at fixed $b+j$ of the all-negative Laurent complex in [the first-jet calculation](README.md#the-filtration). In the open set obtained by deleting lower-rank common-factor pencils and the three-space component, let $Y$ be the common-factor locus on which the quadratic restricted to the four-plane has rank exactly three. In ordinary degree $17$ and principal weight $25$, the $SL_5$-invariant hypercohomology **with support in $Y$ vanishes**. Both possible ranks of the full pencil occur here.

The calculation concerns the first page. It requires no linearity of the unfiltered relative differential over the first form jet.

## Degrees and frames

Write $w$ for principal weight. After the ten-coordinate Laurent shift the auxiliary cohomological degree over the polynomial ring of $A=F_1$ is $d-w$. The letter $A$ has ordinary degree and weight both one. With $s=5-j$ translations the positive cost and positive length are $w-b-2j$ and $d-5+b+j$. Their difference is $5-(d-w)-2b-3j$. A derived section in degree $a$ adds $a$ to that difference. In each auxiliary degree the complex is finite free before localization and bounded above, since every positive jet except $A$ has strictly positive excess. A finite-dimensional Čech resolution therefore has finite diagonals. The degree reached here uses local cohomology with support, including its degree shift.

Put $q=((x^1)^2+(x^2)^2+(x^3)^2)/2$ and take the other two coordinates $y,z$. The slice in the common-factor component is
$$
 A_{l,t}=dz\wedge d(q+lzy+t y^2/2).
$$
The stratum $Y$ is represented by $t=0$ with **polynomial** $l$ including zero. Indeed the common line $dz$ and the kernel line of the restricted quadratic determine the adapted frames. Diagonalize its three nondegenerate variables and absorb their mixed terms with $z$ by shifts of those variables. Determinant one can be imposed by scaling $y$. A variation $dz\wedge\eta+\chi$, with $\chi$ horizontal, belongs to the tangent kernel of the quadratic equations exactly when
$$
 (d q+l z\,dy)\wedge\chi=0,\qquad d(dz\wedge\eta+\chi)=0.
$$
The first Koszul complex has no cohomology in form degree two. For $l=0$ this uses the three regular variables $x^i$ and one zero component. Hence $\chi=(dq+l z\,dy)\wedge\beta$ for a constant horizontal one-form $\beta$. Closedness fixes the horizontal skew part of $\eta$, leaving $10+4$ free components in addition to the four of $\beta$. This is the smooth common-factor dimension $18$ in the ambient pencil space of dimension $40$. There are $22$ independent normal equations. Inside that component $t=0$ gives one further normal.

Write $G=SL_5$. Use the reductive group $K=SO_3\times\mathbb G_m$ acting by rotations and weights $(1,-1,-2)$ on $(x,y,z)$. It preserves the slice, with weights $-5,-4$ on $l,t$. The infinitesimal directions remaining at $t=0$ are
$$
 T_i=x^i\partial_y-lz\partial_{x^i}\quad(1\le i\le3),\qquad C=z\partial_y.
$$
These commute and have trace zero. To see the frame ambiguity explicitly, a transformation of the $t=0$ slice must have $z'=a z$, $x'=Bx+v z$, $y'=b y+u x+c z$. The equations give $aB^{\mathsf T}B=I$, $a b\det B=1$, and fix $v$ in terms of $u$ and the slice parameter. Writing $B=sO$ with $O\in SO_3$ gives $a=s^{-2}$ and $b=s^{-1}$. Modulo $K$ the parameters are the three components of $u$ and the scalar $c$. Thus the space of adapted frames modulo $K$ has affine-four fibers over $Y$, including over $l=0$.

### Why the formal calculation computes supported cohomology

Here are details for using frames without assuming an equivariant normal complement for the nonreductive stabilizer.

Let $B$ now denote the ambient open pencil space and $\mathcal C$ the graded complex over it. Pull the supported complex $R\Gamma_Y\mathcal C$ to $B\times G/K$, complete along
$$
 Z=\{(A,gK):g^{-1}A=A_{l,0}\text{ for some }l\},
$$
and use the relative de Rham resolution along the frame coordinates, holding the original pencil fixed. Its derived pushforward is the original supported complex. To verify this, take supported cohomology first. Its modules are unions of submodules killed by powers of the ideal of $Y$. Flat pullback, tensoring with the flat formal local rings, the finite relative form complex and sections on affine charts commute with these unions. By the ideal filtration it suffices to treat a module on reduced $Y$. After a faithfully flat choice of adapted frame the remaining fiber of $Z$ is affine four-space as above. The formal normal coordinates to this smooth affine fiber in the frame space contract by their Euler field, dividing the summand of positive total normal degree by that degree. For the coordinate description one may lift the affine coordinates and split the conormal projection over the affine fiber, then lift degree by degree. The associated graded map is the identity on the symmetric algebra of the conormal bundle, so it is a formal isomorphism. The ordinary polynomial de Rham contraction on the affine-four fiber leaves the constants. The comparison is the pullback of constants and descends. These operations are bounded in form degree. For a local Čech representative one tensors its localizations with the formal ring, retaining finite pole order on each term.

In the frame trivialization the completion is $G\times_K$ the formal neighborhood of the $l$-line in $B$. Taking $G$-invariants removes the group factor. The frame de Rham operator is the relative Lie differential for $\mathfrak{sl}_5$ modulo $\mathfrak k$, acting on the formal pencil and the jets. This follows by evaluating a relative form at the identity and differentiating it along the group. The remaining $K$-invariants are exact. One can take these operations first at finite jet and formal order and then pass degreewise to the formal limit. The formal contractions below preserve the filtrations and the final weight spaces are finite.

Choose $K$-stable complements at $l=t=0$ to the stabilizer in $\mathfrak{sl}_5$ and to the tangent space of the common component in the pencil space. Denote the resulting $16$ frame coordinates by $\xi$ and the $22$ normal coordinates by $n$. The formal chart is
$$
 A=\exp(\xi)(A_{l,t}+n).
$$
The linearization in $(\xi,l,t,n)$ is invertible on the entire $l$-line. Its determinant at $l=0$ is nonzero and is a semi-invariant polynomial in the single variable $l$ of nonzero torus weight. Such a polynomial with nonzero constant term is constant. The same argument applies to a $K$-stable choice of $22$ quadratic-vector letters dual to the independent normal equations.

Let $D$ be the total differential. Eliminate $\xi,D\xi$ together, then eliminate the $22$ chosen quadratic-vector letters and their $D$-images. For the first elimination use order in $(\xi,D\xi)$, followed by the count of remaining frame ghosts. In positive order the formal de Rham pairs contract by the Euler operator, tensored with the jet differential. The square on individual noninvariant coordinates is a $\mathfrak k$ curvature action. It preserves the indicated ideals and its extra terms have higher frame count. For the second elimination filter by frame count. At count zero the independent normal equations are coordinates and the Koszul pairs are regular. More explicitly, filter next by auxiliary degree plus the number of positive letters other than $A$. The leading operator removes a quadratic-vector letter and multiplies by its equation. The redundant equations become zero after the independent ones are divided out. This gives the comparison by projection. The filtration is bounded in each excess. The comparison holds also with support. In the Čech resolution on $(n,t)$ the regular Koszul pairs give the quotient supported on $t=0$, with no degree shift from the $22$ eliminated normals. On opens inverting a regular coordinate the corresponding Koszul pair contracts. Higher frame terms in the new normal coordinates are nilpotent, so the localized chart comparisons use the same supports.

There remain the three $T_i$ ghosts and the $C$ ghost, plus the linear-jet-free positive complex. The substituted $n$ is at least quadratic, containing a frame ghost and a quadratic-vector letter. In the absence of $T_i$ ghosts this term contains $C$. On scalar jets it vanishes because the eliminated normal directions have no $SO_3$ scalars. Indeed the invariant closed linear forms are spanned by $dz\wedge dq,dy\wedge dq,z\,dz\wedge dy,y\,dz\wedge dy$, whose pairwise wedges are zero. Thus the image of the linearized quadratic equations on scalars is zero.

## Linear homology at $l=t=0$

For the linear differential $[A_{0,0},-]$ use the remaining positive jets of cost at least two, quotienting cost two by $[A_{0,0},F_1]$. The homology agrees with full adjoint homology in these costs. All its representatives are $SO_3$ scalars. They are as follows, with $v,w$ nonnegative integers.
$$
 \begin{array}{ll}
 A_{v,w}: & a\partial_z+u(E_x-y\partial_y),\
    a=z^v q^w,\quad u=-v z^{v-1}q^w/(2(w+1)),\\
 D_{v,w}: & z^v q^w\partial_y,\qquad v+2w\ge2\text{ in both vector rows},\\
 Y_{v,w}: & dz\wedge d(z^v y^w),\qquad w\ge1,\quad v+w\ge3 .
 \end{array}
$$
Here $E_x$ is the Euler vector field of the three $x$ coordinates.

Indeed for an even cycle $V=a\partial_z+X+b\partial_y$, preservation of $dz\wedge dq$ gives $a=a(z,q)$ and
$$
 Xq=-\int_0^q\partial_z a(z,r)\,dr .
$$
The displayed lift has this action and has zero divergence. After removing it, $X$ is tangent to the $q$-levels. The Koszul relation among $x^1,x^2,x^3$ expresses $X$ as the image of a mixed $dy$-component of a closed two-form. Choose its horizontal potential by integrating that component in $y$. A remaining vector has only a $y$ component independent of $y$ by divergence. The possible removals of it now come from closed two-forms on the three $x$ variables, hence are $X' q$ for divergence-free $X'$ there. These contain every nonradial component by the rotation generators acting on polynomials. They have zero rotational average because an averaged divergence-free radial field $f(q)E_x$ satisfies $3f+2qf'=0$. This leaves every $D_{v,w}$, including $w>0$.

For an odd cycle its horizontal part $\gamma$ obeys $d_h\gamma=dq\wedge\gamma=0$, where $h$ refers to $(x,y)$. Koszul exactness in degree two gives $\gamma=dq\wedge\beta$. The same conditions hold for $d_h\beta$, of polynomial degree two lower. Induction followed by the polynomial Poincaré contraction gives $\gamma=dq\wedge d_h f$. Remove it by a vector's $z$ component, correcting divergence in $y$. The remaining potential in $dz\wedge dH$ is determined modulo functions of $z$ and terms $Xq$ with $X$ arbitrary: its divergence can be corrected in $y$. This removes exactly the ideal of the three $x$ coordinates.

## Weights

Use two coordinate weight systems $S=(2,3,1)$ and $P=(1,-1,-2)$ on $(x,y,z)$ with the half-volume correction for forms. The required weights are $(25,0)$. The parameters $l,t$ have pairs $(0,-5),(2,-4)$. Write $l^r t^{-k}$ with $r\ge0,k\ge1$. The pole contributes one cohomological degree. For $u$ of the three shear ghosts and $c$ copies of the central ghost the latter counts are $0\le u\le3$, $0\le c\le1$. Their respective weight pairs per letter are $(-1,2),(-2,-1)$.

At the unmixed pencil the coefficient Koszul homology has translation factors in the $y,z$ directions, with multiplicities $j_y,j_z\in\{0,1\}$, $j=j_y+j_z$. Among the $b$ symmetric cokernel dual factors let $b_x$ count the horizontal $dx\wedge dx$ duals and $b_z$ the $dz\wedge dy$ duals. The rest are $dx\wedge dy$ duals. Their respective pairs are $(1,-2),(1,3),(0,0)$, and the translation pairs are $(3,-1),(1,-2)$. At fixed $d$ the following three columns of the surviving letters must add to
$$
 \begin{aligned}
 \text{excess}&=31-d-2b-3j+u+c,\\
 S-\text{excess}&=d-6+2k+2b-b_x-b_z+c+2j_z,\\
 (P+2S)/5&=10-j_y+c-b_z+r .
 \end{aligned}
$$

| Letter | Excess | $S-$excess | $(P+2S)/5$ |
|---|---:|---:|---:|
| $A_{v,w}$ | $2v+4w-3$ | $2-v$ | $2w$ |
| $D_{v,w}$ | $2v+4w-3$ | $-v$ | $2w-1$ |
| $Y_{v,w}$ | $2(v+w)-4$ | $w-v$ | $w-2$ |

The two vector rows are exterior and the last row symmetric. In degrees $16,17,18$ excess is at most $19$. The second column is at most $3/2$ of excess except at $A_{0,1}$, whose excess is one and second column two. The third column is at most excess except at the same exterior letter. This bounds the two normal exponents. The two horizontal triples of coefficient factors are the vector representation of $SO_3$, as are the shear exterior powers in degrees one and two. A symmetric power of degree $i$ of this vector has spins $i,i-2,\ldots$ by harmonic decomposition. Their tensor product contains spin $h$ precisely for the triangle range of the two spins. In these three degrees every contributing pair has multiplicity one, with at most two horizontal factors.

## Positive coefficient count

For $b+j>0$ use the filtration by positive-jet count excluding the first form, plus frame count plus $r-k$. After normal elimination the leading differential is the linear adjoint differential just calculated and the coefficient Koszul differential at $A_{0,0}$. Terms on the supported row can be represented by the quotient of the localization in $t$ by the formal power series. The ordinary Čech comparison inducing this quotient remains valid for derivatives, which preserve the regular subspace. The filtration is finite at fixed degree and character even before linear homology: the excess bounds the jet letters, then $S$ bounds $k$ and $P$ bounds $r$.

The next operator is the induced bracket on homology with $C=D_{1,0}$ included. Also include the first-form terms $lY_{1,1}+tY_{0,2}/2$ and the two shear actions on the coefficient factors. Indeed the substituted normals have count at least two. Their contribution to a quadratic-vector equation of count two has zero scalar projection by the invariant-pencil calculation. Their contribution to other jets has count at least three before differentiating in a jet. In derivatives of $l,t$ they carry at least one further frame ghost. Thus they do not change this operator. The first-form term at $C$ gives $Dl=-Ct$, $Dt=0$ at this step, with $C$ now also denoting its exterior letter. Filter this operator in turn by pole order, so multiplication by $t$ drops out.

For two vector letters the brackets are
$$
 \begin{aligned}
 [A_{v,w},A_{i,h}]&=(w+h+1)
       \left(\frac{i}{h+1}-\frac{v}{w+1}\right)A_{v+i-1,w+h},\\
 [A_{v,w},D_{i,h}]&=\left(i-\frac{v(2h+1)}{2(w+1)}\right)D_{v+i-1,w+h},\\
 [D_{v,w},D_{i,h}]&=0 .
 \end{aligned}
$$
The brackets on odd letters vanish. The only nonzero vector actions on them are
$$
 [A_{v,0},Y_{i,h}]=(i+v+vh/2)Y_{v+i-1,h},\qquad
 [D_{v,0},Y_{i,h}]=hY_{v+i,h-1}.
$$
Discard potentials independent of $y$ and zero coefficients. These follow by restriction to $x=0$ after removing the horizontal form. This includes the terms with $Y_{1,1}$.

Write $e_y,e_z$ for the exterior translation factors and $Z$ for the $dz\wedge dy$ cokernel dual letter. The coefficient differential has
$$
 De_z=l Z-C e_y,\qquad De_y=0
$$
at fixed pole. This includes the action $[z\partial_y,\partial_z]=-\partial_y$. In the two horizontal triples the $T_i$ send a mixed letter to a horizontal pair by exterior multiplication of its $dx$ with $dx^i$. All other terms are absent after projection. In the three degrees tested, the only nonzero shear matrix with both endpoints present is the invariant map taking one mixed letter at $u=1$ to a horizontal pair at $u=2$. It is nonzero because it is the alternating volume pairing of the three coordinate directions. The two receiving rows have this sole incoming component from the indicated shear pair and no outgoing entry, so the rank test uses coefficient one in their invariant bases.

## Zero coefficient count and the nonlinear action

For $b=j=0$ filter first by the number $u$ of vector shear ghosts. The differential cannot decrease it. At zero vector shears the only frame letter is $C$, whose square is zero. In particular no term replacing a vector shear can be independent of the vector shears. At the $u$-preserving step, $C$ has zero action on the top shear line when $t=0$, since the four linear fields above commute at fixed $l$. The normal substitutions in a $C$-only frame action contain a second $C$ and vanish. Consequently $Dt=0$ at this step, and one can pass to each Laurent pole separately. At fixed pole $Dl=0$.

Restrict the jets to the $SO_3$-invariant slice
$$
 R=q+H(z,y),\qquad
 H=lzy+\sum_{\substack{v+w\ge3,\ w\ge1\\\mathrm{odd\ letters}}} h_{v,w}z^v y^w,\qquad
 F=dz\wedge dR .
$$
The variables $h_{v,w}$ commute. Use vector parameters $a(z,R)$ and $D(z,q)$ with monomials of weighted degree at least two, giving weight one to $z$ and two to $R,q$. Include the term $z$ in $D$ for $C$. In this section $D(z,q)$ denotes the vector parameter. Lift them by
$$
 V=a(z,R)\partial_z+b(z,q,y)\partial_y+u(z,q,y)E_x,\qquad b(z,q,0)=D(z,q).
$$
Here $b,u$ in the vector formula are coefficient functions. Require $V$ divergence-free and $VR-B(z,R)$ independent of $q$ for
$$
 B(z,R)=-\int_0^R\partial_z a(z,s)\,ds+D(z,0)H_y(z,0).
$$
Then $d\iota_V F=dz\wedge d(VR-B)$ by $B_R=-\partial_z a$. Denote the coefficients of $q^i$ in $a(z,q+H),b,u$ by $a_i,b_i,u_i$. Reading the positive powers of $q$ in the second condition and then applying divergence gives
$$
 2u_i=-\frac{\partial_z a_i}{i+1}-b_{i+1}H_y,\qquad
 \partial_y b_i=\frac{\partial_z a_i}{2(i+1)}
                    +\frac{2i+3}{2}b_{i+1}H_y .
$$
Both derivatives use fixed $q,y$ or $q,z$ as appropriate. Solve downwards from the top coefficient. At each Taylor degree this is finite. The induced vector on the parameters of $H$ is minus the variation
$$
 VR-B
 =b_0 H_y+a(z,H)H_z+\int_0^H\partial_z a(z,s)\,ds-D(z,0)H_y(z,0).
$$
This vanishes at $y=0$.

These substitutions give a map of complexes. To check closure, adjoin to $V$ the parameter derivative changing $H$ by $-(VR-B)$. Its action on $z,R$ is $(a,B)$, divergence-free in these two variables. The bracket of two such combined fields again preserves this condition and spatial divergence. At $y=0$ the parameters of $V$ obtained by reading its $z,y$ components are independent of $H$, so the correction from the parameter derivative is zero there. The bracket parameters therefore follow from the spatial bracket at $y=0$. The recursion proves uniqueness of the combined lift. All odd representatives wedge to zero. This verifies the substitution in the full jet equations, including the mixed brackets. The correction coming from $u(z,q,0)$ in the action of $D_{v,w}$ with $w>0$ must be retained. Its term $-z^v q^{w-1}L/2$ cancels the $R$-derivative in the action on $a(z,R)$, where $L=H_y(z,0)$. The eliminated quadratic-vector projections vanish on these scalar fields.

For the comparison filter by positive jet and frame count plus the degree in $l$. The linear adjoint calculation at $l=0$ is first. The substitution on its cohomology is the identity on the displayed representatives. Every representative is a rotation scalar. Hence there is no component at $u=1,2$ after the rotation invariants. At $u=0,3$ the substitution is a quasi-isomorphism by this filtered comparison. This argument requires no choice of an invariant complement for the shear group. It uses the full action, since the induced linear bracket by itself leaves classes.

### Nonlinear coefficients

At $y=0$ the $D$ perturbation of $VR$ is $D(z,0)L$, and
$$
 b_y(z,q,0)=\frac{1}{2q}\int_0^q a_z(z,s)\,ds
       +\frac{2qD_q+D-D(z,0)}{2q}L .
$$
The extra terms of the vector brackets beyond the preceding linear list are therefore, for $h\ge1$,
$$
 [D_{v,0},A_{i,h}]_{\rm extra}=hL A_{v+i,h-1},\qquad
 [D_{v,0},D_{i,h}]_{\rm extra}=(h+1/2)L D_{v+i,h-1}.
$$
Here multiplication by $L$ expands its powers of $z$ into the first index.

For $D_{v,w}$ with $w>0$ the recursion gives
$$
 b_0=\frac{(2w+1)!}{4^w(w!)^2} z^v H^w .
$$
For $A_{v,w}$ substitute $a_i=\binom wi z^v H^{w-i}$ in the recursion. The replay expands the ordered powers of $H$, integrating each $y^\alpha$ as $y^{\alpha+1}/(\alpha+1)$. The sign of the action on coefficient functions is the negative of the displayed variation. On a coordinate of a vector letter the Chevalley–Eilenberg sign is minus its bracket coefficient.

## Ranks

Run `python3 -IB rank3.py | cmp - rank3.log`. The replay uses only the standard library. It verifies that all columns land in the enumerated spaces, checks both consecutive maps compose to zero modulo $1009$, and computes the ranks below by elimination. All divisions in these degrees are by nonzero residues. The maps over the rationals compose to zero by the Lie calculation. Thus the modular ranks give sufficient lower bounds.

| Coefficient count $b+j$ | Vector shear count | Pole orders | Middle dimensions | Incoming ranks | Outgoing ranks |
|---|---|---|---|---|---|
| 0 | 0 | 1–2 | 3, 1 | 3, 1 | 0, 0 |
| 0 | 3 | 1–7 | 106, 66, 37, 17, 7, 3, 1 | 82, 57, 33, 16, 7, 3, 1 | 24, 9, 4, 1, 0, 0, 0 |
| 1 | all | 1–5 | 48, 22, 8, 3, 1 | 44, 21, 8, 3, 1 | 4, 1, 0, 0, 0 |
| 2 | all | 1–3 | 8, 3, 1 | 8, 3, 1 | 0, 0, 0 |
| 3 | all | 1 | 1 | 1 | 0 |

A separate [spatial replay](lift.py) reconstructs the lift by solving first for $u_i$ from the $q^{i+1}$ coefficient of $VR-B$ and then integrating the divergence equation. It uses rational polynomials in $z,y$ and the individual commuting $h_{v,w}$, including $l$. For the $36$ generators in the three rows with $b=j=0$, it verifies [all $241$ nonlinear coefficients](lift.log) after reduction modulo $1009$. The largest odd output has Taylor degree eleven in the potential. Since $H$ starts in degree two, a vector of order greater than ten cannot contribute there. The vector outputs have order at most seven. The maximal output power of $z$ is three and each action differentiates in $z$ at most once. The replay therefore keeps the powers of $z$ through four and the powers of $y$ through twelve.

All $336$ entries at degree seventeen are exhausted. This rules out support on the rank-three restriction stratum as a whole. It does not assert separate vanishing on the open $l\ne0$ stratum or on its complement.
