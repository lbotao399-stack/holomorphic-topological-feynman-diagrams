# Restriction across the unmixed rank-two orbit

Use the [first page](README.md#the-filtration) at $h=b+j=0$, degree seventeen and principal weight twenty-five. Take special-linear invariants throughout. Let $U$ be the open set of map rank at least three. Let $U'$ be the open set obtained by excluding map rank at most one and the closed common-factor locus of transverse rank at most one. On the support of the complex, $U'$ adds to $U$ just the unmixed pencils of transverse rank two. Indeed a two-dimensional image of decomposable two-forms has a common factor. Write $Y'=Z_2\cap U'$ and $Y=Y'\cap U$.

The restriction from $U'$ to $U$ has image of dimension at most $26$ and cokernel of dimension at least $13$. In particular the connecting map
$$
 H^{17}(U,\mathcal C_0)\longrightarrow H^{18}_{U'\setminus U}(U',\mathcal C_0)
$$
has rank at least $13$. This assertion concerns the first page. It does not identify the physical class.

It suffices to bound the image of $H^{17}_{Y'}(U',\mathcal C_0)$ in $H^{17}_Y(U,\mathcal C_0)$ by $26$. Both ordinary groups are quotients by images from the **same** degree-sixteen group. In fact the cohomology sheaves off the integrable pencils vanish and the complements of $Y',Y$ agree on those pencils. Degree seventeen of the complement vanishes by the [first-jet calculation](README.md) and [rank-three calculation](RANK3.md). Naturality of the connecting map puts the entire image from the complement in the image of restriction on supports. Thus the two cokernels are isomorphic. The [lower bound on the mixed orbit](ADJACENT.md) gives $39-26=13$.

## Adapted frames

Use $x=(x^1,x^2)$, $w=(y,t)$, the fifth coordinate $z$, and $s=((x^1)^2+(x^2)^2)/2$. In the frame chart for $Y'$ the linear pencil is
$$
 dz\wedge d(s+z(l_y y+l_t t)).
$$
Both components of $l$ vary polynomially, including at zero. The common line specifies $dz$ up to scale. On its kernel choose the nondegenerate two variables and absorb their mixed $z$ terms by shifts. A transformation between such frames takes
$$
 z'=a z,\qquad x'=Bx+v z,\qquad w'=Cw+Dx+e z,
 \qquad a B^{\mathsf T}B=I,\qquad a\det B\det C=1 .
$$
The two mixed coefficients in $zx$ determine $v$ uniquely. Modulo the reductive group of the block diagonal transformations, the ambiguity consists of the four entries of $D$ and two of $e$. The reductive group contains the rotations of $x$, $SL_2(w)$, the torus scaling $x,z$ with weights $1,-2$, and the simultaneous reflection of $x^1,t$. Thus the adapted frames modulo that group have affine-six fibers. Use the [relative frame resolution](RANK3.md#why-the-formal-calculation-computes-supported-cohomology) completed along the entire $l$-plane. Over $l\ne0$ take $l=(1,0)$ and the subgroup of the reductive group used on the [mixed orbit](TWO-MIXED.md). The adapted frames then have one additional affine direction from the shear $S=y\partial_t$. The map of frame resolutions is pullback to these frames. Both resolutions identify the pullback of constants with the original supported complex by the fiber contraction.

Write $Q=ay^2+byt+ct^2$ for the three transverse coefficients, using $a,b,c$ now for their entries. There is one additional first-order parameter $u$ multiplying
$$
 d(zs\,d\theta),\qquad s\,d\theta=(x^1dx^2-x^2dx^1)/2 .
$$
At $l=0$ the stabilizer dimension is $1+3+1+6=11$. There are $24-11=13$ orbit parameters, the two $l$ parameters, three entries of $Q$, this angular parameter and twenty-one regular equations. The linear calculation below gives the tangent kernel of dimension $13+2+3+1=19$, leaving $40-19=21$ independent equations.

## Scalar form and its residual vector

At $A=dz\wedge ds$ take first the linear adjoint differential. For a closed form in its kernel, the horizontal part on $(x,w)$ is
$$
 g\,dx^1\wedge dx^2+ds\wedge\beta,
$$
where $\beta$ is a one-form in $w$. Indeed its wedge with $ds$ is zero and $x^1,x^2$ are relatively prime. Closedness gives $d_w\beta=0$. Remove the mixed term using a primitive in $w$ as the $z$ component of a vector, correcting divergence in $w$. Now $g$ is independent of $w$. A further $z$ component depending on $(z,x)$ removes exactly the nonradial part by the rotation derivative. The radial remainder has a closed lift $d(K(z,s)d\theta)$ with $K(z,0)=0$, by integrating in $s$. Subtract it. The remaining form $dz\wedge dH$ is taken modulo functions of $z$ in the potential and modulo the ideal of the two $x$ variables. Indeed an arbitrary $x$ component of a vector can have its divergence corrected in $w$. This leaves $H(z,w)$ with zero constant in $w$. In linear order the scalar terms are exactly $l,Q,u$ above.

For a preserving vector its $z$ component depends only on $z,s$. Its action on $s$ is minus the $z$ derivative of the integral of that component from zero to $s$, since the action vanishes at $x=0$. This gives the horizontal Hamiltonians
$$
 f=\frac{z^p s^{q+1}}{q+1},\qquad p+2q\ge2 .
$$
The lift uses $Xx^i=x^i(Xs)/(2s)$ and is divergence-free. After subtracting it the $x$ component is a multiple of the rotation. Remove this by prescribing the $dy\wedge dt$ component of a closed form, integrating in $w$. The remaining vector is vertical and Hamiltonian. In a further removal the $dy\wedge dt$ component must vanish. A primitive may therefore be chosen with vanishing $w$ components. Its two $x$ components give precisely the vertical Hamiltonians in the ideal of $x^1,x^2$, by contraction with the rotation. This leaves the vertical Hamiltonians $U=z^p y^l t^m$ of degree at least three with $l+m\ge1$. In the relative frame algebra include also $zy,zt$ and the four shears $x^i\partial_w$. There are no constant-form removals at linear vector order.

Now set
$$
\begin{aligned}
 H&=z(l_y y+l_t t)+Q+
 \sum_{\substack{p+l+m\ge3,\ l+m\ge1\\\mathrm{potential\ coefficients}}}
 h_{p,l,m}z^p y^l t^m,\qquad R=s+H,\\
 K(z,R)&=\sum_{\substack{p+2q\ge1\\\mathrm{angular\ coefficients}}}
 K_{p,q}z^p R^{q+1},\qquad K_{1,0}=u,\\
 F&=dz\wedge dR+d\big((K(z,R)-K(z,H))d\theta\big).
\end{aligned}
$$
The difference is divisible by $s$. Directly,
$$
 \tfrac12 F\wedge F=-dz\wedge dR\wedge d_w K(z,H)\wedge d\theta .
$$
Up to the common orientation sign its vector is vertical with Hamiltonian $K(z,H)$. In fact this field preserves $H$, so keeping $R$ fixed also keeps $s$ fixed. Its quadratic terms are the Hamiltonians from $uz(z(l_y y+l_t t)+Q)$. These give five independent coefficients $u(l_y,l_t,a,b,c)$.

Use the [Koszul filtration](SLICE.md#all-vector-equations-first) with all vector equations first. The scalar family just displayed, transported by the orbit coordinates, parametrizes the zero set of the **independent** equations. To see this, first undo the orbit transport on the vector equations. Project to the image of their derivative at the origin along a complement containing the displayed vertical Hamiltonians. Such a complement exists by the vector calculation. The projected equations vanish on the family. The form calculation gives the full kernel of the derivative as the tangent to the family with orbit coordinates. The independent equations are therefore regular coordinates transverse to it. This argument works at each Taylor order, taking the vector equations one order higher. The linear changes are invertible along the entire $l$-plane. Their determinants there are semi-invariants for $SL_2(w)$ with nonzero constant term, hence constants. Complements used at the origin are reductive-equivariant. Higher changes are triangular by Taylor order, formal in the first-order normals.

For the orbit elimination one can first use the full frame ghosts and take basic cochains for the reductive group. If $g$ transports the transverse form to $F$, transform the vector ghost back by $g^{-1}$ after subtracting the orbit velocity. This is the ordinary change of frame for the combined spatial and parameter action. Differentiating $F=g\cdot\bar F$ gives the same action on $\bar F$ by the transformed ghost. The Maurer–Cartan identity gives the same ghost bracket. The Koszul part transforms by equivariance of $F\wedge F$ and kills the orbit coordinates and their differentials. Thus the orbit coordinates and their differentials form a formal de Rham factor. Its Euler contraction commutes in the graded sense with contraction by the reductive action and preserves invariants. This removes the orbit variables on the action page without a smoothness assumption on the remaining equations.

Discard the Čech summands inverting $u$, keeping formal powers of $u$. This projection factors the restriction to the mixed chart. There it is an isomorphism on cohomology because $u$ is one of the regular equations after a component of $l$ becomes a unit. Likewise the Čech summands inverting an independent equation contract for the Koszul operator. Divide by the regular Koszul pairs, leaving the all-negative Laurent row in $a,b,c$, in support degree three. Only an upper bound on the image is needed, so the possible loss from forgetting support in $u$ at $l=0$ is harmless. In the scalar coordinates the remaining Koszul operator is
$$
 \kappa=\sum_{\substack{p+2q\ge1\\\mathrm{angular\ coefficients}}}
 K_{p,q}\,\iota_{z^pH^{q+1}} .
$$
Here $\iota$ inserts the indicated vertical Hamiltonian into an exterior cochain. To choose the vector coordinates explicitly, project the vertical Hamiltonian basis along orbit directions to fields tangent to the transverse chart. At $K=0$ these fields are already tangent. For arbitrary $K$ their combination with Hamiltonian $K(z,H)$ is unchanged by this projection since the residual vector preserves $F$ by Jacobi. Thus the displayed contraction holds with the full angular variables. The regular pairs can be removed first since all terms in the redundant equations divisible by regular coordinates can be subtracted using those pairs.

## Weights and the angular variables

Take coordinate weights $X=(1,1,0)$ and $Z=(0,1,2)$ on $(x,w,z)$, with targets $10,10$ by the [compensated rule](README.md#the-local-calculation). Use $H_{p,q}$ for a horizontal vector, $T_{p,l,m}$ for a vertical Hamiltonian and $B_{p,l,m}$ for an ordinary potential coefficient including the two entries of $l$. In the following table $k=l+m$. The three normal entries of $Q$ appear as inverse powers only.

| Letter | Contribution to $M$ | $X$ | $Z$ |
|---|---:|---:|---:|
| $H_{p,q},K_{p,q}$ | $p+2q-1$ | $2q$ | $2p-2$ |
| $T_{p,l,m}$ | $p+k-2$ | $k-2$ | $2p+k-2$ |
| $B_{p,l,m}$ | $p+k-2$ | $k-2$ | $2p+k$ |
| doublet | $0$ | $0$ | $-1$ |
| $Q$ | $0$ | $0$ | $2$ |

Write $n_H,n_T,n_B,n_K$ for the letter counts, $i$ for the number of doublet ghosts and $r$ for total pole order in $Q$. The two equations are
$$
 \sum_{\mathrm{letters}}p=M-10+n_H+n_K,\qquad
 r=n_B-\sum_{H,K}q+M-10-i/2\ge3 .
$$
The terms of $u$ cancel in the first equation. This bounds the powers of $l$, and then $r$, at fixed $M$ and vector count. Formal powers of $u$ cause no convergence issue for $\kappa$ since $n_K+n_T$ is preserved and each fixed such degree is finite. Use the product over these degrees.

At ordinary degree $d$, let $J=n_H+n_T+i$. The Koszul filtration index is
$$
 d-25-3+J=2d+2M-61,\qquad J=2M+d-33 .
$$
Indeed the positive excess of a vector is twice its contribution to $M$ minus one, and that of a form is twice its contribution. Each frame ghost adds one to the required excess. On the action page the differential preserves $M$ and every later differential increases it. In degree seventeen the target has only $M=10,11$ on the action cohomology page by the [mixed calculation](ADJACENT.md). The restriction preserves the filtration since it pulls back frame forms and leaves the three normal variables in place. Only source values $8\le M\le11$ can contribute.

At $M\le10$ evaluation at $K=0$ is injective on the scalar Koszul homology in degree seventeen. For the proof filter by $n_B$, keeping first
$$
 \sum_{\substack{p+2q\ge1\\\mathrm{angular\ coefficients}}}
 K_{p,q}\,\iota_{z^p Q^{q+1}} .
$$
For each $(p,q)$ the affected block consists of the $T$ letters with $z$ exponent $p$ and $w$ degree $2q+2$. These blocks are disjoint. Fix the total multiplicity of each block including its angular letter. Dualize the Laurent row against polynomials in the three entries of $Q$ by residue. The dual complex is free over the polynomial ring, in cohomological degree the number $c$ of affected exterior slots. In each block its differential wedges with the column of coefficients of $Q^{q+1}$ while removing an angular factor. It is exact at positive total angular degree off $Q=0$. Indeed in each block the column has a unit entry locally there, and contraction by a dual row splits the exterior complex up to the last permitted degree. Only angular degree zero can remain in the tensor product.

At $c=0,1,2$ and positive angular degree exactness holds also at the origin. Inductively the cokernel of the preceding differential has a free resolution of length at most $c$ there, so has depth at least $3-c$. Its kernel under the next map has finite length and must vanish. This proves exactness in each homogeneous Laurent degree after dualizing back.

At $d=17$, $J=2M-16$. Thus $c\le2$ unless $M=10,i=0$. In general put $b'=n_K-\deg_u$. The two character equations give
$$
 c+b'\le M-7+i/2 .
$$
Indeed each $B$ contributes at least one to cost plus $p$, each $T$ at least one and each affected $T$ at least two. Each $H$ or $K$ except $u$ contributes at least one to cost plus $p+q-1$. Summing gives
$$
 3M-23-i/2\ge n_T+n_H+c+b' .
$$
At $M=8$ one has $J=i=0$, so $b'\le1$ while the $p$ equation requires $b'\ge2$. For $M=10,i=0,c\ge3$ one has $c=3,b'=0$. A positive angular term there has only $u$. At most one of the three affected letters belongs to the block $p=1,k=2$, since the total $p$ outside $u$ is $n_H\le1$. In the dual complex the part on such a term differentiates only the $u$ block. The ordinary three-entry Koszul complex for that block is exact at positive $u$ degree below three exterior slots. Its preimage still has no other angular letter. This treats the exception and proves the injection.

At $K=0$ the rotation invariants of the doublets are the scalar lines at $i=0,2,4$ and the primitive symmetric square at $i=2$ of the [mixed slice](SLICE.md#the-linear-fields-and-rotation-invariants). The reflection on an $SL_2(w)$ singlet is $(-1)^{15-M}$ with an extra minus sign on the primitive square. In fact the determinant exponent on $w$ is
$$
 \tfrac12\left(\sum_B k+\sum_T(k-2)-2r-i\right)=15-M
$$
and the $x$ reflection gives the primitive sign. Thus $M=10$ leaves just the primitive square. At $M=9$ the scalar $i=2$ would have $n_H=n_T=0$ and cannot satisfy the $p$ equation. The only possibility is $i=0$.

## The action at zero angular coefficient

A Koszul cycle at $K=0$ is killed by all the contractions in $\kappa$. Conversely a scalar cochain killed by those contractions gives a Koszul cycle independent of $K$. Here the latter statement uses the quotient by the regular Koszul pairs. In the original coordinates at $K=0$ such cycles vanish on all insertions $[F,\eta]$ for closed forms $\eta$ of order at least one. This follows by differentiating the Koszul cycle equation there, since $[F,F]=0$. It permits computing the induced action with lifts modulo this image. Boundaries evaluate to zero. The chosen lifts are tangent to $K=0$, so evaluation commutes with the induced action even if positive angular terms have been added to a representative.

For the horizontal Hamiltonian $f=z^pR^{q+1}/(q+1)$ and vertical Hamiltonian $U(z,w)$ take
$$
\begin{aligned}
 X_f z&=f_R(z,R),& X_f w&=0,&
 \delta_f H&=-\tfrac{d}{dz}f(z,H),\\
 X_U z&=0,& X_U w&=(U_t,-U_y),&
 \delta_U H&=-U_t H_y+U_y H_t+c_U(z),\\
 c_U(z)&=(U_tH_y-U_yH_t)|_{w=0}.
\end{aligned}
$$
The derivative is at fixed $w$. Use $X_U x=0$ and $X_f x^i=x^i(X_f s)/(2s)$ with
$$
 X_f s=-f_z(z,R)-H_z f_R(z,R)+\tfrac{d}{dz}f(z,H).
$$
These fields are polynomial, divergence-free and tangent by direct substitution. The combined actions on $R$ are $-f_z(z,R)$ and $c_U(z)$. Horizontal brackets are the [planar brackets](BRACKETS.md#bracket-computation). The bracket of vertical Hamiltonians is $U_tV_y-U_yV_t$. In the order $f,U$ the mixed bracket has vertical Hamiltonian and horizontal $z$ component
$$
 f_R(z,H)\partial_z U,\qquad -c_U(z) f_{RR}(z,R).
$$
Indeed the first is obtained by replacing $R$ by $H$ in $f_R(z,R)\partial_z U$. The difference $sL$ acts by the bracket of $F$ with $d(sL\,d\theta)$, as in the [mixed lifts](SLICE.md#the-scalar-lifts). Here $L$ has no constant term. The second component comes from applying the combined $U$ action to $f_R(z,R)$.

For the doublets use $H_y\partial_{x^i}-x^i\partial_y$ and $x^i\partial_t-H_t\partial_{x^i}$. As on the mixed slice, their bracket gives the insertion of
$$
 E=-H_t\partial_y+H_y\partial_t
$$
times the symplectic line $\omega$, modulo rotations and regular images. The scalar fields act trivially on the doublets modulo images. Their positive parts have no linear derivative, and the linear shears $z\partial_w$ on the constant-form representatives add only terms containing $dz$. In the doublet brackets, a rotation times a nonconstant second derivative of $H$ is the image obtained with that multiple of $dy\wedge dt$, completed to a closed form by $dz$ terms. The primitive square is killed by exterior multiplication by $\omega$. This proves the decoupling used at $M=10$.

## Projection at the last possible weight

At $M=11$ it suffices to bound the image in the mixed top scalar. There is no need for an injectivity assertion on the angular calculation at this weight. Evaluate at $K=0$, take the coefficient with all four doublets and contract by $E$. Its scalar cochain is killed by the previous contractions and also by $\iota_H$ itself, now including $(p,q)=(0,0)$. In relative cochains the quadratic part $Q$ of $H$ is in $\mathfrak{sl}_2(w)$ and drops out of this insertion.

This projection intertwines the differentials up to the sign of contraction. Indeed $E$ is the bracket with a constant multiple of $dx^1\wedge dx^2$. It fixes $F$ and commutes with the combined scalar actions modulo images since their linear parts preserve that constant form. Explicitly, bracketing $f$ with the parameter-dependent Hamiltonian $-H$ gives the vertical Hamiltonian $f_z(z,H)$, covered by the preceding insertions since $p-1+2q\ge1$ when $p>0$. Bracketing $U$ with $-H$ gives $-c_U(z)$, whose vertical field is zero. Its action on the four doublets has trace zero. The doublet bracket entering from two doublets already inserts $E$ and is killed by the second insertion. These statements can equivalently be checked before taking basic cochains for the reductive group, keeping the $Q$ component of $E$. The resulting contraction is horizontal and equivariant.

Restriction to the mixed top quotient factors through this scalar projection. In the mixed frame take $l=(1,0)$ and the terms of $H-zy$ independent of $z$. The fields of the mixed scalar lift are tangent to that choice. Their $z$ components are the same horizontal polynomials and their $w$ components are the [recursively determined vertical Hamiltonians](SLICE.md#the-scalar-lifts), including the linear $\mathfrak{sl}_2(w)$ part when needed. In fact the constant in the combined $R$ action is fixed by the graph at $w=0$. This recovers also the mixed lift with $Xz=0$ and $(X+\delta)R=z^2$. The doublets and $E$ restrict to the displayed mixed doublets and $E$. Thus one reads the mixed top coefficient by insertion in exactly these five directions. Pulling back a scalar boundary from zero scalar ghosts gives the differential of its restricted function, since the lifts have the same parameter action. On the mixed side the generator $E^*(\omega^2+S^*V^*\omega)$ has nonzero coefficient of $E^*\omega^2$. The other mixed sectors have zero degree-seventeen cohomology at $M=11$. Hence the projection detects the entire image there.

Replacing one $T$ letter by its coefficient in $H$ increases $Z$ by two and preserves $X$ and $M$. Removing the four doublets increases $Z$ by four more. In the two character equations for this scalar projection one therefore uses $i=6$. This is a weight shift only. The scalar ghost counts are $0,1,2$ in degrees sixteen through eighteen.

## Finite ranks

Use the scalar action above on the exterior and symmetric letters. At the two source weights $M=9,10$, evaluation on $K=0$ injects the Koszul homology in degree seventeen. A closed element must satisfy both the scalar differential and all indicated insertion equations. Each incoming scalar cochain satisfying the insertion equations gives a Koszul cycle and its boundary evaluates to the stated scalar boundary. For $M=11$ use the projected scalar coefficient with the extra insertion, dividing out by differentials of scalar functions as just proved.

For each shape consisting of vector types, symmetric types and total extra pole order, take the lowering kernel from weight zero to weight $-2$ for the scalar, or from $-2$ to $-4$ for the primitive square. In the latter case the kernel counts the multiplicity of the symmetric square. A letter with $y,t$ exponents $l,m$ goes to exponents $l-1,m+1$ with coefficient $-(m+1)$. On the Laurent monomial $a^{-A-1}b^{-B-1}c^{-C-1}$ the two possible changes of $(A,B,C)$ are $(1,-1,0)$ and $(0,1,-1)$ with coefficients $A+1$ and $2(B+1)$, respectively, discarding negative entries. These are the infinitesimal changes from the same shear of $w$.

The three scalar spaces, the two insertion targets, and ranks after stacking insertions under the scalar differential are as follows.

| $M$ | Scalar spaces in degrees $16,17,18$ | Insertion targets | Augmented ranks | Upper bound |
|---:|---:|---:|---:|---:|
| 9 | $17,29,12$ | $0,0$ | $14,11$ | $29-11-14=4$ |
| 10 | $3428,5167,3386$ | $16,43$ | $2626,2548$ | $5167-2548-(2626-16)=9$ |
| 11 | $2740,11798,18873$ | $0,1596$ | $2740,9045$ | $11798-9045-2740=13$ |

For the incoming rank on the kernel of insertion subtract the dimension of its insertion target from the augmented rank. The replay works modulo $1009$. For every lowering map it checks full row rank, solves for the kernel in free coordinates and verifies the original equations. The unit pivots give the same free coordinates over the integers localized at $1009$. The augmented modular ranks therefore give rational lower bounds. As a check the two consecutive maps compose to zero on the kernel of incoming insertions. Run `python3 -IB crossing.py | cmp - crossing.log` with a C++20 compiler.

Source classes beginning at $M\le10$ can contribute at most $4+9$ dimensions, allowing arbitrary increases of filtration on restriction. Those beginning at $M=11$ can contribute only through the last projection since the mixed target vanishes at larger $M$. Thus the image on supports has dimension at most $4+9+13=26$, proving the claimed obstruction to extension.
