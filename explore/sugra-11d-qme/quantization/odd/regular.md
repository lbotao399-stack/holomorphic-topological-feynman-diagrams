# A global relative class cannot give the Hessian coefficient

Let $E=E(5|10)$ and $\mathfrak h=\mathfrak{sl}_5$, at unit coupling. Use $f=F_0$, $A=F_1$ for the constant and first Taylor terms of the closed two-form. In the relative supported calculation at principal weight twenty, the [nondegenerate transverse Hessian](../hessian.md#local-support-at-the-constant-form-origin) has one degree-fifteen coefficient. Its vertical powers are $1,3$, with all five translations and simple poles in the ten entries of $f$. Indeed at $T=4$ the number $v$ of distinct powers is positive even and $3v=6+2b$ after the Pfaffian differential, where $b$ is the Laurent excess. Thus $v=2,b=0$.

The restriction from $H^{15}_{f=0}(E,\mathfrak h)_{20}$ to this one-dimensional space is **zero**. Consequently, writing $Z$ for the degenerate common-factor pencils in [the support calculation](support.md),
$$
 H^{15}_{f=0,A\in Z}(E,\mathfrak h)_{20}
      \twoheadrightarrow H^{15}(E,\mathfrak h)_{20}.
 \tag{1}
$$
The point of (1) is the relative lift. This permits a further relative calculation with support in the transverse-rank-three stratum.

## A regular test at transverse rank three

Put $q=((x^1)^2+(x^2)^2+(x^3)^2)/2$ and take the remaining coordinates $y,z$. Restrict a global relative Laurent cocycle to the formal neighborhood of
$$
                    A_0=dz\wedge dq.
$$
The support remains $f=0$ alone. In particular the coefficient of $y\,dz\wedge dy$ is a **regular** parameter. Retain only the relative conditions for $K=SO_3\times\mathbb G_m$ acting by rotations on $x$ and weights $P=(1,-1,-2)$ on $(x,y,z)$. This is a map by inclusion into the larger basic complex. Here basic means invariant and annihilated by insertion of the indicated linear fields. The calculation will prove that the larger complex has zero cohomology in the required degree and character.

Use the excess $e$ equal to principal weight minus ordinary degree, including support shifts in the degree. Use the coordinate weights $S=(2,3,1)$ with the half-volume subtraction on two-forms. Both $S$ and $P$ fix $A_0$. A global class of weight twenty and degree $d$ gives
$$
                e=20-d,\qquad S=20,\qquad P=0 .
$$
Indeed $S$ differs from principal scaling by a special-linear scaling. Use horizontal coordinates by omitting the $\mathfrak k$ component of the linear ghost, with $\mathfrak k$ the Lie algebra of $K$. For the torus take the component measured by $\partial_z X^z(0)$, normalized by its value $-2$ on the generator. On horizontal coordinates the projected differential $D$ has square given by a $\mathfrak k$ curvature action. This follows by splitting the linear ghost in the ordinary Cartan identity. In particular $D^2=0$ on the invariant subcomplex, but a single vector coordinate need not have zero second derivative.

### Removing pairs

Count each coordinate of $A-A_0$ and each other jet once, using signed count for Laurent powers. The preserving differential is the linear adjoint differential at $A_0$. The filtration is complete and bounded below in fixed excess. Indeed the only negative excesses before support are contributed by the five translations and finitely many linear ghosts. A further pole in any constant-form coordinate adds two to the excess, positive jets other than the first form have strictly positive excess, and arbitrary powers of $A-A_0$ are completed. This also justifies testing filtered comparisons one count at a time.

The [linear calculation](../../curvature-coupling/fourth-order/pencils/RANK3.md#linear-homology-at-lt0) gives the following pairs.

* Sixteen tangent directions in $A$ pair with linear fields off the stabilizer. The remaining independent normal equations pair twenty-two quadratic vectors with the corresponding first-form coordinates. There are two scalar first-form parameters left, multiplying $z\,dz\wedge dy$ and $y\,dz\wedge dy$.
* The three components $u_i$ of $f$ in $dz\wedge dx^i$ pair with the three $x$ translations by transport. The three components of $f$ in $dx^i\wedge dx^j$ pair with the three shear ghosts $\theta_i$ for $x^i\partial_y$ by $(f\wedge A_0)^\sharp$. Here $\sharp$ means contraction against the inverse spatial volume. The $dx^i\wedge dy$ components, denoted by the triplet $J$, give rotations in $\mathfrak k$ and persist. The last constant-form coordinate is the coefficient of $dz\wedge dy$.
* At higher orders the only linear homology consists of the scalar representatives in the cited calculation. In particular every nonscalar outside the indicated supported factors belongs to an ordinary pair.

For the ordinary pairs choose $K$-stable linear splittings in each weight and use the first coordinate $a$ and its actual image $Da$ as coordinates. Their ideal is stable since $D^2a$ is a curvature action on the entire chosen $K$-module. In the scalar part choose the independent form deviations from $dz\wedge d(q+H(z,y))$ as the first coordinates. To see this choice, a rotation-invariant closed two-form only uses $dz,dy,dq$. An additional $\iota_{E_x}\nu_3$ coefficient $g(z,y,q)$ would satisfy $3g+2qg_q=0$ by closedness, where $E_x$ is the Euler field and $\nu_3$ the three-volume. Thus scalar forms wedge to zero in pairs. Their linear classes are represented by $H$ and each complementary scalar form coordinate pairs with a vector. The remaining scalar vector coordinates can be read from $X^z,X^y$ at $y=0$ as in the lift below. Projection by the ordinary pair ideal is a comparison by the count filtration, since at the linear step the regular pairs contract. Formal coordinate changes used here have invertible linear part.

For the supported pairs use $u_i,Du_i$ and $\theta_i,v_i=D\theta_i$. The support ideal has the same radical in these coordinates. Modulo odd letters, replacing the three $dx^i\wedge dx^j$ coordinates by $v_i$ uses an invertible block of the map $f\mapsto(f\wedge A)^\sharp$, with the other components of $f$ retained. The suppressed terms are nilpotent at each finite jet order. Thus the same local cohomology can be computed with these parameters by the augmented localization complex, or by its top Laurent quotient. The linearized block change is the first count step. The replacement is compatible with finite pole order since the new coordinates reduce modulo nilpotents to an invertible change of parameters of the support ideal.

Multiply the reduced complex by the supported element
$$
             \frac{\prod_i (Du_i)\prod_i\theta_i}
                  {\prod_i u_i\prod_i v_i} ,
 \qquad 1\le i\le3 .
$$
All the paired coordinates annihilate it. Its differential is zero also with the curvature terms. Indeed $D^2 u_i$ is a combination of the $u_j$ and $D v_i$ a combination of the $\theta_j$. The first type kills a simple pole and the second repeats an exterior factor. This gives a chain map from the quotient by the supported pairs since lifts of other factors are immaterial. It is a comparison on the linear step by the one-variable supported calculation. For $u\mapsto Du$ differentiation of the inverse powers leaves only $(Du)/u$, and for $\theta\mapsto v$ multiplication by $v$ leaves only $\theta/v$. Taking $K$ invariants commutes with these operations by reductivity on each finite count.

## The scalar differential

The remaining coordinates consist of $J$ and rotation scalars. First set $J=0$ in the regular coordinate algebra, before taking Laurent coefficients. Use the [nonlinear scalar lift](../../curvature-coupling/fourth-order/pencils/RANK3.md#zero-coefficient-count-and-the-nonlinear-action), now retaining all translations in $y,z$ and the constant, linear and higher form coefficients. In the formulas
$$
 \begin{aligned}
 R&=q+H(z,y),\qquad H(z,0)=0,\qquad F=dz\wedge dR,\\
 X&=a(z,R)\partial_z+b(z,q,y)\partial_y+u(z,q,y)E_x,\qquad
 b(z,q,0)=D(z,q),
 \end{aligned}
$$
$D(z,q)$ denotes a vector parameter. Let $A_{v,w},D_{v,w}$ be the exterior coefficients of $z^v R^w,z^v q^w$ in $a,D(z,q)$, respectively. Both indices start at zero and the sole omission is $A_{1,0}$ for the torus. Write $Y_{v,w}$ for the commuting coefficient of $z^v y^w$ in $H$, with $v\ge0,w\ge1$. The remaining scalar Laurent coordinate is $Y_{0,1}$. The two first-form parameters are $Y_{1,1},Y_{0,2}$.

Here are details verifying extension of the lift to these low orders. For the coefficients of $q^i$ in $a(z,q+H),b,u$, impose
$$
 \begin{aligned}
 2u_i&=-\frac{\partial_z a_i}{i+1}-b_{i+1}H_y,\\
 \partial_y b_i&=\frac{\partial_z a_i}{2(i+1)}
                       +\frac{2i+3}{2}b_{i+1}H_y .
 \end{aligned}
$$
The first condition fixes the positive powers of $q$ in
$XR+\int_0^R\partial_z a(z,s)\,ds$ to zero. The second is divergence zero. Solve downwards for a single input monomial, then extend by formal linearity. The differential of $H$ is the negative of
$$
 b_0 H_y+a(z,H)H_z+\int_0^H\partial_z a(z,s)\,ds-D(z,0)H_y(z,0).
 \tag{2}
$$
Indeed the resulting variation of $F$ equals $-\mathcal L_XF$. The last subtraction makes the variation zero at $y=0$. The conditions impose exactly the vanishing of the complementary scalar form coordinates and their derivatives used in the pair projection. All nonscalar equations vanish on these rotation scalars. The linear coefficient in $X$ along the torus is measured by $a_{1,0}$ since $H(z,0)=0$. The vector differential is the negative bracket read on $X^z,X^y$ at $y=0$, where those two functions are independent of $H$. This gives the required projected action without assuming a vanishing derivative of $H$ at the origin.

Explicitly, before inserting the cochain minus sign the terms independent of $H$ in the vector brackets are
$$
 \begin{aligned}
 [A_{v,w},A_{i,h}]&=(w+h+1)
       \left(\frac{i}{h+1}-\frac{v}{w+1}\right)A_{v+i-1,w+h},\\
 [A_{v,w},D_{i,h}]&=\left(i-\frac{v(2h+1)}{2(w+1)}\right)D_{v+i-1,w+h}.
 \end{aligned}
$$
The extra terms with $D_{v,0}$ first are
$$
 [D_{v,0},A_{i,h}]_{\rm extra}=hL A_{v+i,h-1},\qquad
 [D_{v,0},D_{i,h}]_{\rm extra}=(h+1/2)L D_{v+i,h-1}
 \qquad (h\ge1),
$$
where $L=H_y(z,0)$ multiplies the $z$ monomial. The remaining brackets vanish, and components along the omitted torus are discarded. The formulas follow by evaluating the preceding recursion at $y=0$. In particular the $H_y$ contribution in $u_i$ cancels the $R$ derivative in the action on $a$ from a $D_{v,w}$ with $w>0$. The comparison below also checks the coefficients by a direct spatial calculation.

### The triplet

In the regular reduced algebra, rotational covariance gives
$$
                         DJ=\chi J
$$
for an odd scalar coefficient $\chi$. Indeed a polynomial vector covariant of one three-vector is a multiple of that vector by an invariant scalar, by the rotations fixing a nonisotropic vector and polynomial divisibility of the components. This extends count by count. The torus $P$ acts trivially on $J$, and the rotation curvature acts by a skew matrix. Pair $D^2J=(D\chi)J$ with $J$. It follows that $D\chi=0$ since $J\cdot J$ is a nonzero divisor in the regular coordinate algebra.

Filter the Laurent quotient by the total triplet pole excess. Terms with extra $J$ factors lower it. The preserving differential on scalars is (2) and the vector bracket, together with multiplication from differentiating the triplet poles by $DJ=\chi|_{J=0}J$. We show this last contribution cannot occur at the first exterior-count step.

For a letter let $s=S-e$ and $r=(P+2S)/5$. Its three weights are
$$
\begin{array}{c|ccc}
 &e&s&r\\\hline
 A_{v,w}&2v+4w-3&2-v&2w\\
 D_{v,w}&2v+4w-3&-v&2w-1\\
 Y_{v,w}&2v+2w-4&w-v&w-2 .
\end{array}
$$
A term of $\chi|_{J=0}$ has weights $(-1,1,0)$ with all commuting powers nonnegative. For a single $A$ and any number of $Y$ letters, $e-2r=-1$ gives total first index one. The $s$ condition then gives zero sum of the second indices of all $Y$ letters. This leaves only the omitted $A_{1,0}$. For a single $D$, $e-2r=-1$ gives total first index zero. Now $s=1,r=0$ leave only $D_{0,1}Y_{0,1}$. Its differential contains a nonzero term in $D_{0,1}D_{0,0}Y_{0,2}$ by translation in $y$ in (2). It cannot be closed. Every other candidate has at least three exterior factors, and the scalar differential raises exterior count by precisely one. Thus closedness rules out even this last one-vector term.

It follows that, at each triplet pole excess, filtering further by exterior count gives exactly the scalar differential at the first step. The simple Laurent power and all extra poles in $Y_{0,1}$ must be differentiated in (2). There is no quotient by regular powers of $Y_{0,2}$.

### Degrees and ranks

The three $u_i,Du_i$ residues each contribute $-2$ to excess including their support shifts. The three $\theta_i,v_i$ residues each contribute zero. All six residues have zero $S,P$ weight. The simple poles in $J$ and $Y_{0,1}$ with their support shifts contribute together $(e,S,r)=(4,1,1)$. Write $b_J,b_f$ for the extra pole orders in the triplet and in $Y_{0,1}$. The triplet factor is a symmetric power of the three-vector, with invariant multiplicity one at even $b_J$ and zero otherwise. The remaining polynomial word must have
$$
 \sum e=22-d-2(b_J+b_f),\qquad
 \sum S=19-b_f,\qquad
 \sum r=7-b_f.                                             \tag{3}
$$
Only $A_{0,0},D_{0,0},D_{1,0}$ have negative excess in this word, with total $-7$. Hence in degrees fourteen through sixteen the positive excess is at most fifteen and $b_J+b_f\le7$. For positive letters $s\ge-2e$, and $r\le e$ except at the single exterior $A_{0,1}$ with $r=e+1$. The two zero-excess letters $Y_{0,2},Y_{1,1}$ have $(s,r)=(2,0),(0,-1)$, respectively. This fixes both nonnegative powers after the other letters. In particular all the residual filtrations used above are finite.

The [enumeration](regular.py) gives $1149,326,113$ terms in degrees fourteen through sixteen. For each exterior count in the middle, use the adjacent counts one lower and one higher. The [ranks](regular.log) are as follows.

| $b_J$ | Exterior count | Source | Middle | Target | Incoming | Outgoing |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 3 | 21 | 75 | 95 | 21 | 54 |
| 0 | 7 | 1113 | 250 | 18 | 232 | 18 |
| 2 | 7 | 14 | 1 | 0 | 1 | 0 |

All products of consecutive matrices vanish modulo $1009$. They vanish over the rationals by the differential calculation on invariants. The modular ranks exhaust every middle dimension and therefore prove exactness over the rationals. This proves vanishing in the regular $K$-basic completion in degree fifteen.

The [separate replay](regular-check.py) uses the [spatial lift](../../curvature-coupling/fourth-order/pencils/lift.py) with the constant form and both first jets included. It reconstructs the action on $R$ before imposing divergence. It checks all [762 nonlinear coefficients](regular-check.log) on the 48 generators needed for the two matrices. For a target $Y_{p,s}$ a vector of indices $v,w$ in a nonlinear term obeys $v\le p+1$, $w\le s$ and $v+w\le p+s$, by (2) and the positive $y$ degree of $H$. The maximal $p,s,p+s$ here are $3,8,8$. The vector corrections use first index at most four and second index at most five. Thus the replay includes all required inputs, with one extra degree for differentiating in $z$ or $y$ in (2).

## Detection of the nondegenerate Hessian after restriction

Take the regular family with $H(z,y)=t y^2/2$ and extend scalars to the Laurent series field in $\sqrt t$. In this section write $x$ for all four horizontal coordinates, including $y$, and set $G=\operatorname{diag}(1,1,1,t)$. Write $u$ for a horizontal covector and $B$ for a constant horizontal two-form. Use
$$
 Q_u=\tfrac12 (x+G^{-1}u)^{\mathsf T}G(x+G^{-1}u),
 \quad F=dz\wedge dQ_u+B,\quad
 X=\tau+\rho x+(a_0+a_1Q_u+a_3Q_u^3)\partial_z .
 \tag{4}
$$
Here $dQ_u$ is the spatial derivative. The horizontal translation $\tau$, the matrix $\rho\in\mathfrak{so}(G)$ and the three $a$ coefficients are odd. For a horizontal covector $\beta$ define $M_B\beta=(dz\wedge\beta\wedge B)^\sharp$ and put $L_B=M_B G$. Use the horizontal orientation followed by $dz$, with $\operatorname{Pf}(B)$ the coefficient of $B\wedge B/2$ in the horizontal volume. The equations on (4) are
$$
 \begin{aligned}
 D\rho&=\rho^2+L_B,& D\tau&=\rho\tau+M_B u,&
 Du&=-G\tau-\rho^{\mathsf T}u,\\
 DB&=-\rho^{\mathsf T}B-B\rho,& Da_0&=\operatorname{Pf}(B),&
 Da_1&=Da_3=0 .
 \end{aligned}
$$
Indeed $M_B$ is skew, $DQ_u=-(\tau+\rho x)\cdot dQ_u$, the vertical field preserves $F$, and the mixed wedge in the vector equation is $M_B(Gx+u)$. This proves the chain substitution, including linear terms of $X^z$ that need not vanish away from $u=0$.

Use the all-negative Laurent row in $u,B$. The substitution of the $K$-basic completion lands in the three-rotation basic part of (4). The remaining torus condition can be forgotten. The map is defined on the completion since $A-A_0$ is a multiple of $t$ and all other substitutions use only bounded jet products at fixed excess. In particular the inverse powers of $t$ in (4) have a common finite lower bound on each such component.

A global relative class lands first in the **four**-rotation basic part of (4). This restriction detects the unique Hessian coefficient. To check it, take the coefficient of
$$
              \tau^1\tau^2\tau^3\tau^4 a_0a_1a_3
$$
and then the Laurent residue in $u,B$, with $\rho=0$. The functional kills every boundary. Indeed $-G\tau$ acting on $u$ differentiates Laurent coefficients with zero residue, and replacing $\tau$ or $a_0$ cannot produce the top exterior coefficient. In the [Hessian filtration](../hessian.md#local-support-at-the-constant-form-origin) the surviving generator has $b=j=0$, the lowest possible filtration value. It thus has a representative there, since there are no lowering terms at that value. All translations and the simple poles are present, and the positive part evaluates nontrivially on $Q_0\partial_z,Q_0^3\partial_z$. Formula (4) at this pole order sets $u=B=0$ in regular factors, so the displayed functional is nonzero on that generator. This test factors through restriction to the nondegenerate open. For example in the [affine resolution](../hessian-transgression.md#an-equivariant-model-on-the-open) of the open, choose a dual coordinate solving the affine equation at the fixed nondegenerate pencil, invariant under its four rotations by reductivity, and set its differential to zero. This is compatible with the substitution since the first jet is fixed.

### Forgetting one rotation direction

It remains to prove that passing from four-rotation to three-rotation basic cochains in (4) is injective on cohomology. Write $\omega=-\rho$, with curvature $\Omega=-L_B$, and use the quadratic invariant
$$
                         p(U)=\operatorname{Pf}(GU).
$$
The skew matrix $M_B$ is the horizontal dual of $B$ up to a common sign, so $\operatorname{Pf}(M_B)=\operatorname{Pf}(B)$. Hence
$$
                 p(\Omega)=\det(G)\operatorname{Pf}(B)=t\,Da_0 .
$$
Let $\omega_0$ be the projection to the rotations of the first three coordinates. The transgression
$$
 T_3=2\int_0^1 p\big(\omega-\omega_0,
          D\omega_s+\omega_s^2\big)\,ds,\qquad
 \omega_s=\omega_0+s(\omega-\omega_0)
$$
uses the symmetric polarization of $p$. It is three-rotation basic, and $DT_3=p(\Omega)$ since $p$ vanishes on this three-dimensional block. Consequently $T_3-t a_0$ is a closed multiplier on supported cochains. On the three complementary rotation directions it restricts to
$-\tfrac43 p(\omega,\omega^2)$, a nonzero volume form. Indeed their brackets are rotations within the first three coordinates, so the curvature in the integral on these directions is $(s^2-1)\omega^2$. The Pfaffian pairs each direction mixing the fourth coordinate with the rotation in the two remaining coordinates, and the three contributions have the same exterior sign.

Filter by degree outside the rotation ghosts. The width is bounded by three. At the preserving step one takes relative rotation Lie algebra cohomology with the other variables as coefficients. This is the four-rotation invariant coefficient space tensored with degrees zero and three of the sphere $SO_4/SO_3$. For instance, on compact forms, identify the relative complex with invariant differential forms on the sphere with values in the constant representation. Averaging computes the invariant part of its cohomology. The connected group acts trivially on the scalar sphere cohomology. This applies on finite-dimensional coefficient modules and then their union, including the Laurent rows. Conjugating the metric after adjoining $\sqrt t$ gives the same calculation over the chosen field.

The two rows are represented by four-rotation basic cochains and their products with $T_3-t a_0$. These two maps, the second shifted by three, give a filtered comparison already on that page. Thus the first map is injective on cohomology.

The restriction of a global class to the three-rotation model is zero by the regular completion calculation. Injectivity and the residue test force its Hessian coefficient to vanish. The relative restriction to the invertible three-space piece already vanishes by [the planar ranks](support.md#removing-the-invertible-pencil). The remaining nonintegrable region is acyclic. This proves (1) by the sequence of supports.

## Replay

~~~sh
python3 -IB regular.py | cmp - regular.log
python3 -IB regular-check.py | cmp - regular-check.log
~~~
