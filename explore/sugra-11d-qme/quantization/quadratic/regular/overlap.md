# Removing both scalar inputs by changing the supported lift

Assume the [Bianchi equations](bianchi.md) with the same absolute right side, and the vanishing of the degree-five output after setting aside the two closed frame generators. On the regular frame the remaining scalar output is zero. The two lift changes below leave the ordinary interactions and the absolute obstruction class unchanged.

## Two classes on the puncture

Let $P_2$ be the trace of the square of the curvature of the linear connection. Its degree-three transgression $e_3$ satisfies $Qe_3=P_2$ on invariant absolute cochains. This is the [first transgression](radial.md#comparing-the-two-frame-complexes). For $T=7,11$ let $\psi$ be the relative puncture class corresponding to a degree-nine planar cocycle of weight $2T$ with normal polynomial one in the [relative puncture formula](../../odd/support.md#the-relative-puncture). Use the [Metoki cocycle](../../../further-twist/coherence/planar.md) at weight fourteen and the [area cocycle](area22.md) at weight twenty-two. Write $k=3,5$, respectively. The degrees at principal weight $5T$ are
$$
\begin{array}{c|rrrr}
 T & \psi & P_2^k\psi & e_3 P_2^k\psi & P_2^{k+1}\psi \\ \hline
 7 & 2 & 14 & 17 & 18\\
 11 & -2 & 18 & 21 & 22
\end{array}
$$
The product $e_3 P_2^k\psi$ is closed in the quotient of invariant absolute by relative cochains since its differential is relative. Write $\partial$ for the connecting map from the puncture $F_0\ne0$ to support at $F_0=0$. Up to the common suspension sign the resulting change of supported quotient lift is
$$
                    e_3 U,\qquad U=\partial(P_2^k\psi).
                                                        \tag{1}
$$
This follows directly in the augmented complex. The absolute transgression is global. Its differential multiplying a relative cochain disappears in the quotient. Replacing the connection by the frame connection gives the same formula in cohomology. Indeed interpolate the connections on the polynomial de Rham interval, with the relative cocycle pulled back constantly. The entire differential of the product, including the interval term, is relative. In particular no higher group generator is required in (1).

These changes can be made on the common lift of the Bianchi equations. Start the first quotient puncture cocycle at order zero in $\epsilon$. Extend through order three using the quotient puncture vanishings in degrees $20,22,24$ at $T=9,11,13$ in the [support comparison](bianchi.md#transfer-and-the-fifth-input). At the second step only order three is needed for the cocycle starting at order two. The next equation is closed at each stage by the square of the truncated differential. Apply the connecting map for the whole truncated differential. This gives homogeneous changes to the supported input equations, mapping to zero without support. The absolute pair is untouched. At $T=7$ the two required insertion tests are unchanged, since the corresponding absolute puncture groups in degrees $10,8$ vanish. Equivalently, positive group operations of degrees greater than three cannot come from the three connection slots of the displayed quotient cocycle.

## The residue on a rotation axis

Use the [scalar section](rotation.md#horizontal-scalar-action-at-nonzero-curvature) before imposing poles. Write $\beta$ for the rotation vector, $\Omega$ for the torus curvature. In this section $U$ denotes the supported coefficient in (1), so the squared rotation parameter of the scalar lift is written $\beta\cdot\beta$. Keep the three center coordinates $u$ in the $x$ directions. Before projecting out the connection letters the translated section is
$$
      F_u=F(x+u,y,z),\qquad X_u=X(x+u,y,z)-Qu ,
                                                        \tag{2}
$$
where the last term is an $x$ vector. The chain identity follows by differentiating the translation in the two jet equations. Insertion of a linear frame generator on $Qu$ cancels its action on the displacement. Thus (2) also works on basic cochains. Pullback to this section replaces constant-form support by $u=\beta=f=0$, where $f=Y_{0,1}$. In fact, modulo the odd letters the three $dz\wedge dx$ coefficients are $u$, the three $dx\wedge dy$ coefficients are $\beta$, and the $dz\wedge dy$ coefficient is $f$.

Here are details on using (2) with the [supported pairs](../../odd/rank-three.md#the-supported-pairs-and-the-curvature-term). Use the exact section obtained by setting the removed pairs to zero, with leading terms given by the scalar lift. Translating it may require bringing the first jet back to its slice. The linear frame change with its Maurer term leaves the pullback of a relative cochain unchanged. In formal coordinates the center and its differential replace the three constant coefficients and their translation partners by the identity block at the base. For the other eliminated pairs subtract from each first member its value on (2) in the retained coordinates, and take the actual horizontal differential as mate. This gives coordinates by the original invertible linear splitting. For the connection one can extend its value on (2) by the same splitting. The shear and twenty-two normal mates still generate the missing support equations together with $u,\beta,f$, modulo odd variables. Indeed their changes vanish modulo those equations since the odd-free differential of a scalar odd coordinate is zero, the center curvature term vanishes at $u=0$, and the original transverse blocks are invertible. The formal inverse therefore preserves the support radical. Ordinary pairs contract as before. For an odd first member and even supported mate one may forget the mate support and set the pair to zero. The comparison is the Koszul contraction on the punctured mates, or the supported residue comparison with the class of the unit in the ordinary pair. This works successively by the same signed pair filtration. On the remaining even center pairs, the residue inclusion is the product of the three horizontal differentials divided by the three coordinates. Its value is determined at $u=Qu=0$, the original scalar section. These operations use finite jets at each formal order and finite pole orders on each class.

Forget just the support in $f$. Restrict the rotations to the circle about the third axis and take
$$
          \beta=(0,0,\gamma),\qquad u=(0,0,t).
$$
Here $t$ is the center displacement, unrelated to the Hessian coefficient. Take support in both $\gamma,t$ by the two augmented localizations. For the horizontal differential $D$, take the residue $Dt/t$ in the second variable. This is a chain projection since $D^2t$ is a multiple of $t$ without $Dt$. The remaining coefficients use strictly negative powers of $\gamma$. The restriction of the original level $m$, in the basis in which $\beta\cdot\beta$ lowers the level, has multiplier
$$
              (\gamma^2+\Omega^2)\gamma^{-2m-2}
              \pmod{\text{nonnegative powers of }\gamma},
                                                        \tag{3}
$$
up to a common nonzero scalar.

To verify (3) keep the affine resolution of the rotation puncture with $\beta\cdot\xi=1$, $D\xi=\eta$, $\beta\cdot\eta=0$, $D\eta=\beta\times\xi$. With this choice of rotation orientation,
$$
 D\big(\beta\cdot(\xi\times\eta)\big)
      =(\beta\cdot\beta)\big(\xi\cdot\xi+\xi\cdot(\eta\times\eta)\big)-1 .
$$
Indeed $\eta\times\eta$ is parallel to $\beta$ since $\beta\cdot\eta=0$. The second factor on the right is closed, also by direct differentiation. Its $(m+1)$st power on the puncture represents an invariant supported class of degree $-3-4m$ after the connecting map. Restriction to $\xi=(0,0,1/\gamma)$, $\eta=0$ gives $\gamma^{-2m-2}$, nonzero in the one-variable pole quotient. These are therefore the [one-dimensional radial levels](radial.md#the-supported-curvature), with one common normalization by the lowering identity. The calculation is over the polynomial curvature ring, so it applies with scalar coefficients and their curvature-dependent differential. In particular use the puncture resolution for this restriction before taking the three-variable Laurent row.

For an explicit chain comparison write $z_0=\beta\cdot\beta$, $v=\xi\cdot\xi$, $w=\xi\cdot(\eta\times\eta)$, $r=\xi\cdot\eta$ and $j=\beta\cdot(\xi\times\eta)$ just on this resolution. Over the polynomials in $z_0,v$ the invariant forms have generators $1$, $r,j$, $w$ in fibre degrees $0,1,2$, respectively. This follows by contracting the three vectors with the metric and volume, using $\beta\cdot\xi=1$, $\beta\cdot\eta=0$ and $2rj=(z_0v-1)w$. Independence holds already where $z_0v-1$ is invertible. The differential satisfies
$$
 Dv=2r,\quad Dr=0,\quad Dw=-2r,\quad Dj=z_0(v+w)-1.
$$
Projection to the top fibre de Rham cohomology on the augmented complex sends $v^n w$ to $z_0^{-n-1}/(n+1)$ and kills the lower fibre degrees. Indeed the top part of $D(v^n j)$ gives exactly the relation $(n+1)z_0 v^n w-n v^{n-1}w$, the second term omitted for $n=0$. The quotient uses strictly negative powers. This identifies the Laurent row with its lowering normalization. Evaluation on the axis instead sends $v^n$ to $z_0^{-n}$ and kills positive form degrees. The difference, evaluation minus projection, has homotopy
$$
                    v^n r\longmapsto\frac{z_0^{-n-1}}{2(n+1)}
$$
zero on all other displayed generators and their $v$ powers. This follows by substitution in the four differential formulas, before the common support suspension. It is linear over $z_0$ and thus commutes with extension to scalar coefficients, with the ordinary tensor signs. In particular (3) uses the actual cochain comparison even for a cocycle mixing several radial levels.

For the independent center support take the two transverse complex eigenlines. On either line $u_\pm$, its horizontal mate obeys $D^2u_\pm=(\Omega\pm\mathrm i\gamma)u_\pm$ up to the simultaneous connection convention. The augmented representative of its supported residue is the pair
$$
                  (\Omega\pm\mathrm i\gamma, Du_\pm/u_\pm).
$$
Pulling back to the zero line leaves its first component. Their product is $\Omega^2+\gamma^2$. This calculation can first retain the center Laurent row, whose simple residue is invariant under the change of basis, then use the displayed augmented representatives after restricting the rotation parameter. It proves (3). In particular neglecting the two transverse Euler factors would test the wrong level.

By the [count-two ranks](physical.md#dimension-bound-for-the-physical-coefficient), the relative $U$ of degree $T+8$ may start at count six. Forgetting $f$ now starts at count seven, the ordinary differential of a Laurent lift of the count-six part. In (3), $\Omega^2$ begins at count four. Hence the coefficients to read at count seven are
$$
\begin{array}{c|c|c}
 T & \gamma\text{ power} & \text{original level of }U \\ \hline
 7 & -2 & 1 \\
 11 & -4 & 2
\end{array}
$$
At $T=7$ all higher levels must be retained while taking the ordinary differential. After the level shift these are exactly the coefficients of the [fifth test](zfifth.md). At $T=11$ the [quintic projection](axis.md) kills all positive powers of $\beta\cdot\beta$ in that differential. The two tests are insensitive to a full boundary on this target. After the center residue the even poles are $\gamma^{-2m}$, $m\ge1$. For an ordinary primitive the [index equations](pairs.md#weight-bounds-and-filtrations) use $h=1-4m$. At count two the first-index sum would be $1-\#D-2m<0$. Thus only the increment-one boundary of a count-six primitive can enter, annihilated by the respective tests. Odd powers do not mix with the even ones.

## Pulling the planar class back to the two charts

In (2) after restriction the spatial jets are fixed by the transverse circle. Denote spatial position along its axis by $s$. On the fixed three-space with coordinates $s,z,y$, the restriction of $F$ is a closed form of rank two wherever its constant coefficient is nonzero. The vector $X$ is tangent to this three-space. The curvature vector $(F\wedge F)^\sharp/2$ is tangent as well and contracts to zero against $F$ by the five-dimensional wedge identity.

Take a formal plane through the center with embedding $e$ and $e^*F=dp\wedge dq$. The planar field is the projection of $X-Qe$ along the kernel of the three-dimensional form. Indeed extend the plane coordinates by flowing in the kernel direction. In the resulting three coordinates the form is identically $dp\wedge dq$. The transformed vector preserves this form by the form equation, so its first two components are Hamiltonian and independent of the third coordinate. The vector equation on these components is the planar equation since the curvature lies in the kernel. This argument includes the differential of every parameter in $e$. Applying the planar relative cocycle therefore gives a closed pullback.

We verify that this computes the restriction of the specified puncture class, including the change of plane. Use the circle-fixed **jet slots** and the centralizer of the circle in $SL_5$. On the open where the fixed three-space form has nonzero constant term, the [chart calculation](../../../curvature-coupling/second-order/README.md#1-puncture-the-ten-dimensional-space-of-constant-two-forms) restricts to these slots. In fact the constant form is the sum of a three-space form and a multiple of the transverse area. Its square pairs this multiple with the one translation in the three-space kernel. The other two translations survive. At the next step the linear complexes at a split plane are exactly the circle-fixed subspaces of the original linear complexes. Taking fixed vectors is exact at each Taylor order. Thus the surviving slots are the planar ones and the tangent directions of the three-space form orbit. The centralizer acts transitively on that orbit, with local frames obtained by choosing the plane and fixing the remaining determinant on a normal line.

The [split moving-frame comparison](../../odd/support.md#the-relative-puncture) now applies with the same restriction to fixed slots. Concretely the split stabilizer has planar $SL_2$ and the diagonal normal torus on the kernel line and the two transverse eigenlines. Its normal Weil pairs are the two traceless diagonal components. They contract on each split chart and the linear connection comparison passes to relative cochains as before. Thus a class here is determined by its split restriction with these normal curvatures. On the split family the plane construction gives exactly the planar cocycle, with no normal curvature factor, as does the restriction of $\psi$.

For descent one may adjoin the choices of $e$ and their differentials, taking basic cochains for changes of linear symplectic frame. The space of image planes at first order is affine over the base, parametrized by splittings of the kernel line. At each higher order the new homogeneous embedding term must solve the planar divergence equation for the discrepancy of $e^*F$ from $dp\wedge dq$. This is a surjective linear map with affine solution space, by polynomial integration in one planar coordinate. Thus the added relative de Rham directions contract at each finite order. The construction is basic for the ambient linear frame, since insertion on $Qe$ cancels insertion on $X$, and is planar basic by the choice of cocycle. On two charts one may therefore evaluate on two sections and use the integral of the differential in a connecting polynomial family on their overlap. This computes the same Čech class by the interval identity. Only finite jets are needed. This argument uses the whole fixed three-space jet algebra on the open, so it does not require restricting a chosen formula for an inverse to the split comparison.

Now pull back along (2), with the support in $f$ forgotten. The open cover is $t\ne0$, $\gamma\ne0$. In the augmented two-chart complex the image in the two-variable pole quotient is the overlap term, with terms regular in either coordinate discarded. At exterior zero the spatial form on the fixed three-space is
$$
      F=dz\wedge(s\,ds+H_y\,dy)+\gamma\,ds\wedge dy .
$$
On $t\ne0$ choose $y=0$, on $\gamma\ne0$ choose $z=0$. For a parameter $\lambda$ and $a=1-\lambda$ use on their intersection
$$
   s=t+v,\qquad p=v+\frac{a v^2}{2t},\qquad
   z=-\frac{a q}{t},\qquad y=\frac{\lambda q}{\gamma}.
                                                        \tag{4}
$$
In this formula $p,q$ are plane coordinates. The radial argument in the [rotation lift](rotation.md) is $s^2/2$. The two endpoint embeddings are regular on their respective charts. The pullback of the displayed spatial form is $(1+av/t)\,dv\wedge dq=dp\wedge dq$. For the full form preserve the planes and correct the coordinate $p$ by integration of the pulled-back density at fixed $q$. The corrections start at exterior two. This also gives a family over the overlap with the required endpoint regularity. All choices respect torus scaling, assigning $p$ the weight of $s$ and $q$ its opposite.

The planar cocycle has nine slots. The two differentials $Dt,d\lambda$ each fill one slot, so exterior count seven on the scalar output needs only the leading form and the count-one vector. Indeed higher embedding corrections of exterior two cannot affect this term, and the scalar differential raises exterior count. The curvature factor $P_2^k$ can likewise be evaluated as $(-2\gamma^2)^k$ at this count.

## The overlap integral

Write $A,B,C$ for the spatial functions in the [rotation lift](rotation.md#horizontal-scalar-action-at-nonzero-curvature), with $R=s^2/2+H$. Use
$$
 G=A+\gamma s B-\int_0^z C(w,0)\,dw,\qquad
 J=\int_0^q w H_y(-aw/t,\lambda w/\gamma)\,dw.
$$
The Hamiltonian evaluated in the planar cocycle is, up to a spatial constant,
$$
\begin{aligned}
 g={}&e^*G-\frac a t\int_0^q (QH)(-aw/t,\lambda w/\gamma)\,dw
   -H_t\,Dt-H_\lambda\,d\lambda,\\
 H_t={}&q+\frac{a q}{t^2}(tv+v^2/2)+\frac{a\lambda}{\gamma t^2} J,\\
 H_\lambda={}&\frac{v^2 q}{2t}+\frac{J}{\gamma t}.
\end{aligned}                                                   \tag{5}
$$
For the first line use $Q\alpha+\iota_XF=d_{\rm sp}G$ with $\alpha=-R\,dz+\gamma s\,dy$. The correction is necessary since $e^*Q\alpha=(a/t)(QH)\,dq$. The other two lines follow by contracting $F$ with the two derivatives of (4) at fixed $p,q$, then integrating the resulting planar one-forms. The $t$ derivative includes the translation of the center. For example the coefficient of $dv$ for the $\lambda$ derivative is $vq/t$ and for the $t$ derivative it is $a(t+v)q/t^2$.

Take the coefficient of $Dt\,d\lambda$ and apply the ordinary seven-letter functional at the indicated weight. Integrate in $\lambda$ from zero to one. Up to the nonzero trace factor $(-2)^k$ and the common residue orientation one may put $t=\gamma=1$ during this calculation. To see this, let $L$ denote form count, $b$ the number of $D$ ghosts, $V$ the sum of all first indices, $W_0$ the sum of form second indices, and $M$ the sum of exterior second indices. Every retained term of (5) in the nine slots has total $q$ power $V+W_0+2=T+9$, the corresponding total $p$ power also $T+9$. This follows from the spatial recursion, since a $z$ derivative in a coefficient is accompanied by a $y$ integration. The two differential slots contribute one initial $q$ each. The powers of $t,\gamma$ in the coefficient before multiplying by the trace factor are
$$
             2M+14-b-(T+9)-V-2L+1,\qquad b-W_0 .
$$
Indeed an $A_{i,j}$ slot starts with $t^{2j+2-i}$, a $D_{i,j}$ slot with $\gamma t^{2j+1-i}$, and each form $Y_{v,w}$ contributes $t^{-v-2}\gamma^{-w}$. Each $p$ power reduces the $t$ exponent by one, and $H_\lambda$ contributes one additional power of $t$. These rules follow termwise in (5) or by (4) of the rotation lift. The test data give
$$
\begin{array}{c|rrrr|rr|r}
 T & M-L & V & W_0 & b & t & \gamma & \gamma\text{ after the trace}\\ \hline
 7 & 3 & 6-b & 8+b & b & -1 & -8 & -2\\
 11 & 4 & 0 & 18 & 4 & -1 & -14 & -4
\end{array}
$$
Both results therefore select exactly the required poles.

The [coefficient calculation](overlap.py) expands $v$ by inversion of (4) and evaluates (5). It rechecks every pure $q$ coefficient of the ghost part directly from $\iota_XF$ at $p=0$. At $t=\gamma=1$ its $q$ derivative is
$$
      B_y-B_z+H_y\big(\lambda A_{q_{\rm rad}}
                  -a(B+B_{q_{\rm rad}})\big),\qquad q_{\rm rad}=s^2/2 ,
$$
where spatial partial derivatives hold the other arguments $z,y,q_{\rm rad}$ fixed. This follows from the vector lift on setting $s=1$.

For each term of a planar cocycle, substituting (5) is a determinant. The [contraction](overlap.cpp) assigns the commuting form factors to slots, treating equal factors as indistinguishable. In a fixed assignment each column has only one possible $q$ power. Grouping columns and rows by this power gives smaller determinants, including both permutation signs. The $\lambda$ degree of the coefficient of $p^i q^j$ is at most $i+j$, so the full integrands have degree at most $32,40$. Interpolation at consecutive integers starting at zero and integration use only units at $251$. The [replay](overlap.log) gives
$$
\begin{array}{c|rrr|r}
 T & \text{planar terms} & \text{ordinary tests} & \text{matrix entries}
       & \text{integral modulo }251 \\ \hline
 7 & 666 & 7379 & 2713 & 110\\
 11 & 144299 & 53 & 3789 & 220
\end{array}
$$
The tests and both planar cocycles lift to characteristic zero as in their cited constructions. The values therefore prove two nonzero rational pairings.

First add a multiple of the $T=7$ lift change to set the [first test](zfifth.md) to zero. This makes the initial class exact on the regular quotient. Apply the [Bianchi reduction](bianchi.md#keeping-the-absolute-pair-when-the-first-class-vanishes), retaining all induced changes. Next add a multiple of the $T=11$ lift change. It starts at the $C$ position and extends to $E$, so it leaves the earlier choices and the absolute pair fixed. It sets the [quintic test](axis.md) to zero. The augmented joint rank there makes the positive-level class exact and the scalar output vanishes.

Run `bash overlap.sh | cmp - overlap.log` from this directory.

## Returning to the full first jet

Take the common [physical choice](../../frame-insertion.md#one-choice-at-order-four) through order six. The [degree-nine insertion](../../frame-insertion.md#four-and-six-inputs), [degree-seven calculation](seventh-seven.md) and [degree-five calculation](seventh-nine.md) remove all the positive frame components in that order. The two changes above solve the scalar test for exactly the same absolute right side. By [injectivity on the regular frame](puncture.md) the resulting restriction vanishes on $O$, with support in $F_0=0$. This argument uses regular first-jet parameters throughout. In particular it imposes no condition on $F_2$.

Let $Z_2$ be the [common-factor pencils of transverse rank at most two](../../../curvature-coupling/fourth-order/pencils/#the-filtration), including zero. Every singular three-space pencil belongs to $Z_2$. Indeed its image has dimension at most two in the second exterior power of a three-space, hence has a common line factor. Closedness then gives a horizontal potential, and the transverse Hessian rank is bounded by the map rank. A map-rank-three common-factor pencil cannot be a three-space pencil, since a fixed line in three dimensions supplies only two independent wedges.

On the complement of $Z_2$ the two closed parts of the integrable locus are therefore disjoint. Delete the three-space part or delete the common-factor part. The intersection is acyclic by the [nonintegrable contraction](../../mixed-gluing.md#the-two-restrictions-at-the-mixed-orbit). The first restriction has just been removed and the second vanishes by the [two physical pairings](../../origin/physical-pencil.md). The support sequence and the [constant-form comparison](../../origin/puncture.md) give
$$
 [R_7]\in\operatorname{im}\left(
 H^{23}_{F_0=0,\,F_1\in Z_2}(E(5|10))_{55}
 \longrightarrow H^{23}(E(5|10))_{55}\right).
$$
Here $R_7$ includes all nine [insertions](../../filtered.md#the-seventh-order-class). This places its class with a single global lift. It does not yet give a global primitive.
