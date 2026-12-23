# The two map-rank-three slices near a regular pencil of quadrics

Let $F_*$ be a formal closed two-form satisfying $F_*\wedge F_*=0$ with constant term zero. Suppose its first jet $A$ has map rank three and its second jet $H$ is a [regular pencil of quadrics](adjoint.md). There is no vector homology for the full adjoint differential at $F_*$. This includes arbitrary higher Taylor coefficients of $F_*$ satisfying the equation. We also determine the parity of the absolute supported complex completed at this field.

Precisely, complete at $X=0,F=F_*$ and impose support in $f=0$ and in the orbit of $A$ in the first jet, using its formal germ. The parity counts exterior vector letters plus Čech degree. The cohomology has only the following parity:
$$
 \begin{array}{c|rrr|c}
 \text{transverse rank}&\text{support coordinates}
        &\text{paired coordinates}&\text{passive poles}&\text{parity}\\\hline
 3&34&33&1&\text{odd}\\
 2&35&33&2&\text{even}
 \end{array}                                                     \tag{1}
$$
Both cases are possible. If $M$ is a rank-four member with kernel line $y$ of a regular pencil and $L$ another generator, take $F_*=d(z+L)\wedge dM$ with $dz$ in the image of $M$. The two cases correspond to a nonisotropic or isotropic covector for the nondegenerate form on the quotient by $y$.

## The lowest weighted form

Use the [first-jet incidence](nearby.md) to write
$$
                  A=dz\wedge dM,\qquad H=dL\wedge dM .
$$
Here $M$ has rank four and $L(y,y)\ne0$ on a generator of its kernel. Choose linear coordinates with $y$ the kernel direction, also denoting its coordinate by $y$. Use $q$ for half the sum of the squares of the $x$ coordinates. In the two cases respectively the quadratic $M$ can be written as
$$
     q(x^1,x^2,x^3)+\kappa z^2/2,\quad\kappa\ne0,
              \qquad\text{or}\qquad q(x^1,x^2)+zw.
$$
This follows by splitting the nondegenerate transverse block, absorbing mixed terms by shifts and using a shift of $w$ by $z$ in the second case. A constant multiple of coordinate volume has no effect on the calculations.

A volume-preserving formal coordinate change tangent to the identity puts the form in the shape
$$
                           F_*=dz\wedge dR .
$$
Here and below these coordinate changes preserve the two supports since their action on the first jet at $f=0$ uses only their linear part. To check the claim, first use a quadratic divergence-free field $Y$ with $Yz=L$, compensating the divergence by integration along $y$. On subtracting $\mathcal L_Y A$ the second jet becomes $dz\wedge d(-YM)$. In particular the cubic has zero $y^3$ coefficient and the coefficient of $zy^2$ or $wy^2$ is nonzero by [the mixed test](nearby.md#the-incidence-at-nonzero-first-jet).

At any later order $j$, suppose all lower terms are divisible by $dz$. Let $d_h$ denote exterior differentiation in all other coordinates. Write $\theta=d_h M$. The horizontal two-form part $\gamma$ of the degree-$j$ jet satisfies
$$
                   d_h\gamma=0,\qquad \theta\wedge\gamma=0.
$$
The second relation follows at order $j+1$ in the four-form equation since lower terms wedge to zero. The four entries of $\theta$ are three independent linear forms and a zero, giving Koszul exactness in exterior degrees one and two. Thus $\gamma=\theta\wedge d_h u$ for a polynomial $u$. Indeed divide by $\theta$ to write $\gamma=\theta\wedge\beta$, apply induction to $d_h\beta$ of lower polynomial degree, and correct $\beta$ by a multiple of $\theta$ to make it horizontally closed. Horizontal polynomial integration gives $u$. This term is removed by a degree-$j$ divergence-free field with prescribed $z$ component, adjusting the divergence in $y$ again. The remaining closed form with a $dz$ factor has a horizontal polynomial primitive. Successive changes converge in Taylor order.

Give the coordinates the following weights. In each case the indicated $R_0$ is the part of $R$ of least weight, up to functions of $z$ that do not enter the form:
$$
 \begin{array}{c|rrrr|l|r}
   &x^i& y&z&w &R_0&\mathrm{wt}(R_0)\\\hline
   3&3&2&2&-&q+\beta zy^2&6\\
   2&2&1&2&2&q+w(z+\beta y^2)&4
 \end{array}
 \qquad\beta\ne0.                                               \tag{2}
$$
In the first row, terms involving an $x^i$ in a cubic have higher weight. Remove the $z^2y$ term by shifting $y$ by a multiple of $z$. In the second row there can additionally be terms $y^2x^i$ at weight four. Remove these by completing the squares, shifting $x^i$ by multiples of $y^2$. The remaining $y^4$ and $zy^2$ terms are removed by shifting $w$ by a linear combination of $y^2,z$, since modulo a multiple of $z^2$ their sum is divisible by $z+\beta y^2$. All changes have determinant one. No higher Taylor term contributes to these weights except the quartic already included.

## The two horizontal Gaussian calculations

First consider $F=dz\wedge dR_0$ alone and polynomial vector fields homogeneous for (2). Let $Y$ preserve the form and the volume. Put $a=Yz,b=YR_0$. The four entries of $\theta=d_h R_0$ form a regular sequence. They are the three $x^i$ and a nonzero multiple of $zy$ in the first row, or $x^1,x^2,z+\beta y^2,2\beta wy$ in the second. Then
$$
             a,b\in\mathbb C[z,R_0],\qquad a_z+b_{R_0}=0.         \tag{3}
$$
Indeed $da\wedge dR_0+dz\wedge db=0$ gives $d_h a=u\theta$ by Koszul division. The same reasoning applies to $d_h u\wedge\theta=0$ at strictly smaller weight. Integrating the resulting polynomial in $R_0$ leaves a function of $z$. The assertion for $b$ follows from the remaining components of the same equation.

Use $z\ne0$ and pass to an algebraic extension to take square roots. In the first row rescale $y$ to make $R_0$ a fixed nonsingular quadratic in four horizontal variables. The volume density in the new coordinates is a nonzero constant times $z^{-1/2}$. In the second row take $\eta=z+\beta y^2$ near either root of $z+\beta y^2=0$, with $\eta$ the new coordinate replacing $y$. The quadratic becomes $q+w\eta$ and the volume density is a constant times $(\eta-z)^{-1/2}$.

Let $\langle-\rangle$ be the normalized formal Gaussian for this fixed quadratic with exponent $-tR_0$. It is specified by the integration by parts rule
$$
   \langle\partial_i p\rangle=t\langle(\partial_i R_0)p\rangle,
                       \qquad\langle1\rangle=1
$$
in the four horizontal directions. This is the [algebraic Gaussian](adjoint.md#the-vector-calculation) after linear diagonalization. It applies to formal series at horizontal zero by the coefficient of each power of $t^{-1}$. Euler differentiation gives $\langle R_0^n\rangle=(n+1)!\,t^{-n}$. In the second row the $\eta,w$ moments vanish unless their two exponents agree, by invariance under opposite rescaling. Consequently multiplication by the volume density on any function of $z,R_0$ has the same Gaussian value as multiplication by a constant times $z^{-1/2}$, since only its constant term in $\eta$ contributes.

Write $a=\sum a_n(z)R_0^n$, $b=\sum b_n(z)R_0^n$. Applying the rule to the divergence equation in the new coordinates gives
$$
   \partial_z\big(z^{-1/2}\langle a\rangle\big)
                            + t z^{-1/2}\langle b\rangle=0 .
$$
Here $\partial_z$ holds the new four horizontal coordinates fixed, so that the horizontal part of $YR_0$ is all of $b$. The coefficient of $t$ gives $b_0=0$. For $n\ge0$ the remaining equations and (3) give
$$
  a_n'-\frac{a_n}{2z}+(n+2)b_{n+1}=0,\qquad
  a_n'+(n+1)b_{n+1}=0,\qquad
                2z a_n'+(n+1)a_n=0 .
$$
No monomial $z^j$ with $j\ge0$ satisfies the last equation with nonzero coefficient. Thus $a=b=0$.

In the original coordinates contract the horizontal volume with $Y$. The resulting three-form is horizontally closed and killed by $\theta$. The regular sequence gives Koszul division through exterior degree three. The same induction as for $\gamma$ above, now in weight, writes this three-form as $\theta\wedge d_h\lambda$ for a one-form $\lambda$. Therefore $Y=(F\wedge d\lambda)^\sharp$, up to the choice of volume sign absorbed in $\lambda$.

This proves exactness on vectors for both weighted models. It also proves it for $F_*$ itself. Take the least-weight part of a nonzero formal cycle, subtract its primitive wedged with the full $F_*$, then continue in increasing weight. All spatial coordinate weights are positive and contractions by the volume have fixed weight, so the primitives converge as formal series. This procedure uses the higher terms in the actual equation $F_*\wedge F_*=0$.

## Support and elimination of pairs

The first-jet orbit is smooth. Its common-factor parameters are the line of $dz$ and the quadratic modulo $z^2$. At map rank three the factor is unique, recovered as the kernel of wedging the first jet with a covector. Hence these give regular local parameters on the common-factor component. Its dimension is $4+14=18$. Its normal space of dimension $22$ is detected by the linearization of $A\wedge A=0$, by the same horizontal two-form division used above. Explicitly a linear horizontal part is $\theta\wedge\beta$ with constant $\beta$, accounting for four line variations. The remaining forms divisible by $dz$ come from the fourteen quadratic variations.

In transverse rank three the two additional normal coordinates in this component are the $zy,y^2$ coefficients of the potential. In transverse rank two they are the $y^2,yw,w^2$ coefficients, since the transverse symmetric matrix has a two-dimensional kernel and the $zw$ coefficient is nonzero. These counts follow by splitting off the invertible block of the transverse Hessian. In rank three its kernel has dimension one, and the mixed coefficient on that kernel must vanish to give map rank three. The adapted linear changes are transitive in each case, with determinant one imposed by rescaling the kernel direction. Thus with $f=0$ there are $34$ or $35$ support coordinates.

Before the supported pairs, fix an ordinary formal linear frame using the orbit directions in $A$ and **two further coordinates of the quadratic jet**. Write $v=z$ in transverse rank three and $v=w$ in transverse rank two. In either case $K$ is spanned by the $v,y$ axes. Evaluate $H(Z)(\partial_z,\partial_y)$ for $Z\in K$. Its mixed $vy$ coefficient is nonzero and its $y^2$ coefficient is zero at the given field, by (3) of [the incidence calculation](nearby.md). The two extra coordinates are the $vy,v^2$ coefficients of this evaluation, fixed at their central values.

The determinant-one torus of weights
$$
 \begin{array}{c|rrrr}
  &x^i&z&y&w\\\hline
 3&1&-2&-1&-\\
 2&1&-2&-4&4
 \end{array}
$$
preserves $A$ and acts on the mixed coefficient with weight $-6$. The shear $v\partial_y$ preserves $A$ and varies the $v^2$ coefficient by the mixed coefficient. Its action on the mixed coefficient at the given field is zero. Thus the two added tangent directions are independent. Neither coefficient sees $\mathcal L_{X_2}A$ for any quadratic field $X_2$, since at $Z\in K$ the variation is $A(X_2(Z))$ and its evaluation on $(\partial_z,\partial_y)$ vanishes. This remains true with $A$ fixed and arbitrary quadratic-jet variations.

For the frame, exponentiate the sum of a complement to the stabilizer of $A$ with the span of the torus generator and shear just selected. The formal inverse exists by the invertible tangent blocks. As in [the tangent elimination](../mixed-support.md#the-supported-pairs-at-the-fixed-representative), transport the jets to this slice and add the Maurer form to the transported linear ghost. The differentiated slice constraints determine the corresponding components of the linear ghost. The discarded frame coordinates and their differentials are ordinary de Rham pairs, and the support of $f,A$ depends only on the transported data. This gives an ordinary contraction preserving the Laurent orders.

Use the differential on the completed generators at $X=0,F=F_*$. The following pair choices have invertible linear blocks.

* Retain three components of $f$ pairing with translations by $A$. Retain two first-jet normal coordinates pairing with the translations in $K$. In (2) these last translations differentiate $\beta zy^2$ in $z,y$, or $\beta wy^2$ in $w,y$ respectively. In rank two extra cubic terms proportional to $yw^2,w^3$ can only add higher powers of $w$ to these variations. The two selected coefficients are $zy,y^2$ or $y^2,yw$. Use the actual differentials of these five even coordinates for their five odd mates.
* Choose six linear ghosts whose differentials pair with the six horizontal components of $f$. The horizontal two-form wedged with $A$ is injective on these six components, since three independent horizontal covectors cannot all wedge to zero with a nonzero two-form in dimension four.
* Choose twenty-two quadratic vector ghosts whose differentials pair with the independent normals of the common-factor component. The linear block is the normal map just described. The term involving $f\wedge H$ in the same equations is retained.

For the last two sets use the actual differentials of the chosen odd coordinates for their even mates. These changes keep the support radical. Modulo exterior letters the first six equations replace the horizontal $f$ by an invertible block in the constant-form ideal, keeping the other four components. The last twenty-two replace normal coordinates by the quadratic equations modulo $f$, with invertible normal derivative. The exterior terms entering these finitely many equations are nilpotent. This gives thirty-three pairs of supported even coordinates and odd partners.

Work on the Laurent row as in [the mixed-frame calculation](../mixed-support.md#the-supported-pairs-at-the-fixed-representative). Eliminating the pairs by their odd-over-even residues leaves the differential with the pairs set to zero. Indeed the signed count of all pair coordinates is at most zero. Its negative degrees contract for the preserving differential, and multiplying by the top residue kills each pair coordinate. Starting with finite pole order, the corrections terminate upon reaching count zero.

There remain one or two even supported coordinates. Their ideal is stable under the remaining differential. Here are details accounting for the exterior terms in the support normalizations. Write $X_i$ for the remaining transported vector jets, including the reconstructed components, and $A'$ for the transported first jet. Write $A$ still for the fixed central pencil. The linear ghost components left after the frame choices and the six supported pairs have dimension
$$
             24-\dim(\text{orbit of }A)-2-6
                         =\begin{cases}0&\text{in rank three},\\
                                        1&\text{in rank two}.
                           \end{cases}
$$
Indeed the six independent directions $(A\wedge f)^\sharp$ are in the stabilizer and have zero projection onto the two added constraints. The first fact follows from the decomposability and closedness of $A$. For the second use $\mathcal L_{(F_*\wedge f)^\sharp} F_*=0$ for a constant two-form $f$, since contraction of the decomposable $F_*$ with that vector is zero. In order two the only other term is the variation by a quadratic vector, already seen to have zero projection. Choose the six components dual to these directions, and in rank two denote the sole remaining linear ghost by $\epsilon$.

Set the remaining support coordinates to zero, in addition to the paired coordinates. With $\epsilon=0$ the constraint equations have the solution
$$
                       f=0,\quad A'=A,\quad X_0=X_1=0
$$
for arbitrary remaining jets on the frame slice. In particular the only quadratic-vector variation in the two added frame constraints has zero projection. The invertible blocks in the coordinate changes prove uniqueness.

In rank two allow $\epsilon$. The same equations then have a solution with $f=0$, $X_0=0$, $X_1$ a multiple of $\epsilon$ in the stabilizer of $A$, and $A'-A$ a multiple of $\epsilon$ in the twenty-two normal coordinates. To check this, the differentiated linear-ghost equations are satisfied because $X_1^2=0$. The twenty-two differentiated quadratic-ghost equations solve the normal coordinates by the normal map against the term $[X_1,X_2]$. All terms quadratic in $\epsilon$ vanish. The first-jet variation is zero because $X_1$ stabilizes $A$ and its product with $A'-A$ vanishes. The two extra differentiated frame conditions determine the two remaining components of $X_1$ along the torus and shear. After substitution of the solved normals their coefficient matrix is the original invertible one modulo the ideal of deviations. This includes the contribution from the action of $X_2$ on the normal coordinates. These equations use the free component $\epsilon$ as prescribed. Again uniqueness follows from the coordinate changes. Consequently the differentials of $f,A'$ vanish on the remaining zero support in both cases, proving stability of its ideal.

The linear differential on the remaining generators has only even cohomology by the full adjoint calculation. One may dualize using the space of linear functions depending on finitely many jets, since its algebraic dual is exactly the product of the homogeneous test spaces. The pair eliminations above remove acyclic linear pairs. The remaining supported coordinates are linearly closed. They are also independent in this even cohomology. Indeed the variation $dz\wedge dy$ and, when needed, $dz\wedge d(w^2)$ are actual linearized form cycles at $dz\wedge dR$. They give the two independent evaluations, with no change in the other selected support or frame coordinates.

For precision use the completion of the free supercommutative algebra by total degree in deviations, with finite polynomials at each degree. Lift a basis of linear homology and of the first members of the remaining linear pairs to formal coordinates. Replace each second member by the actual differential of its first member. Each even homology coordinate can be corrected to a closed formal coordinate. In fact at each successive deviation degree the first error is a closed odd polynomial for the linear differential, hence exact by the linear pair contraction. For the remaining supported homology coordinates take every correction in their ideal. This is possible by the stability just proved, since the linear pair contraction preserves the ideal of those homology coordinates. These changes are invertible by substitution degree by degree. The corrected supported coordinates generate the same ideal by their invertible linear block. Therefore on the remaining Laurent row all ordinary pairs contract without changing a pole order. Its cohomology consists of even passive variables and the simple Laurent line with every excess pole allowed. This proves (1), since each of the thirty-three paired residues contributes one exterior generator and the support shift counts all the support coordinates.

## Scope of the parity test

For a class of degree $d$ and principal weight $P$, projection of a frame monomial of degree $l$ gives parity $d-P-l$ modulo two before centering the formal variables. The first-jet and constant-form support degrees are included. At the physical degrees $d=T+12,P=5T$, an odd frame degree therefore has zero completed projection with the second support in (1). At the two lower degrees $(18-l,35)$ and $(20-l,45)$ the parity is even for odd $l$, giving zero completed projection with the first support in (1). In either slice the [two-insertion argument](frame.md#the-two-step-equation) applies when both lower equations have been lifted compatibly with that same support.

These statements concern formal restrictions with the displayed orbit support. They do not replace a theorem on global sections along the orbit, or supply the lower supported lifts. The pullback of a class with only $f$ support would require a separate comparison.

The [rank checks](adjacent.py) use the weights in (2) and compare the wedge image with the joint kernel of divergence and variation of the form through vector weight eleven. They also check the two orbit dimensions, the normal map, the constant-form rank and the parity counts. Run `python3 -IB adjacent.py | cmp - adjacent.log` here. The Gaussian argument treats every weight.
