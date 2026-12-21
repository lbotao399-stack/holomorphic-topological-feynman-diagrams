# The first higher Koszul arrow on the mixed orbit

At $h=b+j=2$ the supported group on this orbit, in ordinary degree seventeen and principal weight twenty-five, has dimension **one**. The group is taken at fixed $h$ in the [first-jet filtration](README.md#the-filtration). This calculation does not imply that the class extends across the lower orbits, survives the filtration by $h$ or pairs with the fourth residual.

By the [transport calculation](TRANSPORT.md), the only remaining arrow is from ordinary degree sixteen, $M=8$, to degree seventeen, $M=9$. We show that its projection to the top ideal quotient vanishes. That projection detects the entire target.

## Comparing the second differential

Use the formal frame complex of [the slice calculation](SLICE.md). Denote the Koszul operator by $\kappa$ and the remaining operator by $\delta$. On the vector ghost $X$ and the closed form $F$, the equations are
$$
 \kappa X=\tfrac12[F,F],\qquad \delta X=-\tfrac12[X,X],\qquad
 \kappa F=0,\qquad \delta F=-\mathcal L_X F .
$$
Here the spatial vector bracket is extended by exterior multiplication of the ghost coefficients. All frame equations are relative to the reductive stabilizer. The remaining operator also acts on the coefficients by the linear part of $X$ and by translation transport for the linear part of $F$.

Let $p_0$ be evaluation on the slice and the chosen lifts of the quotient fields. On Koszul homology this is restriction of the action algebroid to the slice. Write $D$ for its differential including transport. Substitute into the original variables formal expressions with a parameter $\epsilon$, giving an evaluation $p_0+\epsilon p_1+\epsilon^2p_2+\cdots$. Choose the first corrections so that
$$
 p_0\delta+p_1\kappa=Dp_0 .
$$
On functions of the form variables this follows from tangency. On a vector ghost the discrepancy of the bracket of lifts from the chosen lift is an image $[F,\eta]$ with $\eta$ closed of order at least one. Use that $\eta$ for the correction to the form, choosing a section of the image in each Taylor degree. The first correction to the vector can be chosen freely. The choices can be made equivariantly for the reductive group. In the supported calculation project away the Čech summands inverting a regular equation. In the remaining summands expand substitutions of the shifted normal coordinates in $\epsilon$ before passing to the Laurent row.

The coefficient of $\epsilon^2$ in the discrepancy for $\kappa+\epsilon\delta$ is
$$
 R=p_1\delta+p_2\kappa-Dp_1 .
$$
It is a derivation along $p_0$ because the lower discrepancies vanish. It kills $\kappa$-boundaries and satisfies $DR+R\delta=0$ on $\kappa$-cycles, by squaring the two differentials. For a representative $u$ with $\kappa u=0$, $\delta u+\kappa v=0$,
$$
 Ru=p_0\delta v-D(p_1u+p_0v).
$$
Thus $R$ computes the next arrow. Its filtration increase is four in the indexing of [the transport calculation](TRANSPORT.md#remaining-arrows).

Use orbit coordinates to extend the slice cochains to the full Koszul homology before applying $R$. Explicitly, with orbit parameter $g$ acting on a slice point, subtract the orbit tangent field $(dg)g^{-1}$ from a combined field and transport the difference by $g^{-1}$. This gives the slice field. Transport the coefficient letters by the same group element. The product rule for the bracket identifies the full algebroid with the pullback of the slice algebroid, with a formal tangent factor in the orbit coordinates. In particular the projection to the slice is a chain map and the extension by pullback is inverse to restriction on cohomology by the formal de Rham contraction. These formulas use the complements in the slice comparison, including only the orbit coordinates transverse to the stabilizer. The extension and restriction commute with the relative reductive action. Below $R$ denotes the resulting operator on slice cochains.

## Calculation with no scalar ghosts

Keep the scalar potential $H$ of [the slice](SLICE.md). Let $P=H-ay^2-byt-ct^2$, and let $q$ be the horizontal gradient of $s+zy+H$ in the order $x^1,x^2,y,t$. Write $Q$ for the Hessian of $s+ay^2+byt+ct^2$ and $N$ for the horizontal Hessian of $P$. Use $A,B,C,D',E$ for the five real exterior generators dual to $A_1,A_2,C_1,C_2,E$ here. Products among them are exterior. With scalar ghosts set to zero, the lifted vector is $X=Jq$, with zero $z$ component and
$$
 J=\begin{pmatrix}
 0&0&A&-C\\
 0&0&B&-D'\\
 -A&-B&0&-E\\
 C&D'&E&0
 \end{pmatrix}.
$$
Its relative differential is $DJ=JQJ$ with the rotation entry omitted. In fact $X\cdot\partial X=-J(Q+N)Jq$, with the minus from the ghost coefficients.

For a horizontal skew matrix $L$ denote by $\alpha(L)$ the horizontal two-form with entries $\frac12\varepsilon_{ijkl}L^{kl}$ in this order of the four coordinates, where $\varepsilon_{1234}=1$. Write $\eta=\pm1$ for the orientation sign in $[F,\alpha(L)]=\eta Lq$. The same sign multiplies every term below. Since $J$ is constant in the spatial variables, $\alpha(-JNJ)$ is closed, as is also seen in the expansion below. Set
$$
 \Phi=ABE,\qquad \Psi=(BC-AD')E/2,\qquad \Theta=CD'E,
 \qquad f=\Phi P_{yy}+2\Psi P_{yt}+\Theta P_{tt}.
$$
Use the first corrections
$$
 p_1 F=\eta\,\beta,\qquad \beta=\alpha(-JNJ),\qquad
 p_1 X=\eta f\partial_z.
$$
They start in linear spatial order and the vector is divergence-free. The term $[F,p_1F]=-JNJq$ gives the required bracket discrepancy. In particular
$$
\begin{aligned}
 \beta={}&[AB P_{yy}+(BC-AD')P_{yt}+CD' P_{tt}]\,dy\wedge dt\\
 &+(AE\,dx^2-BE\,dx^1)\wedge dP_y
 +(D'E\,dx^1-CE\,dx^2)\wedge dP_t .
\end{aligned}
$$
Here $d$ on spatial expressions denotes ordinary exterior differentiation. Put $L=2\Phi P_y+2\Psi P_t$. For the unit column $e_y$ in the $y$ direction the identities used are
$$
\begin{aligned}
 (D\beta+\mathcal L_X\beta)_{\rm horizontal}
    &=-df\wedge(q_i\,dx^i),&
 \iota_{Je_y}\beta&=-f\,dy-dL,\\
 Df&=0,& Xf&=0,\\
 \beta\wedge\beta&=0,& J(f e_y+\nabla L)&=0 .
\end{aligned}
$$
The first identity follows by cancellation of the undifferentiated Hessians. In horizontal bivectors the $D$ term is $-JQJNJ+JNJQJ$ and the algebraic part of the Lie derivative is $J(Q+N)JNJ-JNJ(Q+N)J$. What remains is $X$ differentiating $N$ in the displayed two-form. The rotation component of $DJ$ drops out since $N$ only has $y,t$ entries. The primitive triples are closed since $DE=-AC-BD'$ and each other ghost differential contains $E$. The expansion gives $\beta\wedge\beta=0$. The replay verifies the remaining identities coefficientwise in the second and third derivatives of $P$.

Since $\mathcal L_{f\partial_z}F=df\wedge(q_i\,dx^i)+dz\wedge f\,dy$, these identities give
$$
 RF=\eta\,dz\wedge dL,\qquad
 RX=-\eta f J e_y=-\eta J\nabla L .
$$
In the vector formula the first equality reads $-\eta[f\partial_z,X]$ with the odd vector coefficients reordered as displayed. Equivalently, $RF$ comes from $RH=\eta L$, and $RX$ is the induced variation of $Jq$ with $RJ=0$, since $R$ crosses the odd matrix $J$. In particular there is no scalar vector output with four ideal ghosts. On the coefficient module use the linear action of $\eta f\partial_z$ and the correction to translation transport from the linear part of $\eta\beta$.

## What can contribute at one scalar ghost

The preceding tangency calculation implies that $R$ cannot decrease the scalar ghost count $K$. Its part preserving $K$ anticommutes with the ideal differential by $DR+RD=0$. A term preserving $K$ on a scalar ghost must be one scalar ghost times three ideal ghosts. Its triple is closed for the ideal differential, since $D$ of a scalar ghost starts at two scalar ghosts. The only invariant closed triples are in the span of $\Phi,\Psi,\Theta$. Indeed three doublet ghosts have nonzero rotation charge, and for a triple containing $E$ the other two must be killed by exterior multiplication by $AC+BD'$. This is the primitive space of [the slice](SLICE.md). Thus no explicit mixed correction of scalar fields is needed.

At $d=16$, $M=8$ one has $K=-1-g$. For $K=0$ the required ideal cohomology is zero. Remove that component by a boundary. At $K=1$ one needs $g=-2$. The character gives $v\ge-4$. For $v\ge-2$ the required ideal cohomology again vanishes. The rational ideal calculation, with positions as in [the transport calculation](TRANSPORT.md), gives the following strings under $S$.
$$
\begin{array}{c|c|c}
 v&\sigma&\text{intervals}\\ \hline
 -3&1&[-2,2]\\
 -4&-1&[-3,3],\ [-1,1]
\end{array}
$$
At $v=-4$ all eight positive factors are cubic potential coefficients and the exterior test is $S$. Indeed their total weight is eight, and $v=20+v'-(3x/2+z)$ with $v'$ the $V$ flag. Each positive letter contributes at most three times its positive weight to $3x/2+z$, with equality only on a cubic. In the short interval the scalar differential from $K=0$ is an isomorphism of dimension $37$. The replay checks this by acting with $S$ on the string and the eight factors. Its other components can only increase $v$. Subtract such boundaries to discard the short interval. The target top quotient has $g=1$, $K=1$. Source terms with $K\ge2$ therefore make no contribution.

Write $\pi$ for the projection to the metric Laurent row in the top ideal quotient. For a class $w$ in either remaining source string,
$$
 \pi(\Phi w)=\pi(\Psi w)=\pi(\Theta w)=0 .
$$
At $v=-3$ the products have $v=-5,\sigma=-1$, above the metric root. At $v=-4$ the products have $v=-6,\sigma=1$, so their image must have position zero. The highest position three in the long string times the triple positions $-1,0,1$ cannot reach zero. The three products still vanish after applying $S$ to the source, by Leibniz and preservation of the span of the triples. This proves the claim on the whole string. It kills all corrections to scalar ghosts as well as $R$ acting on the positive potential coefficients. The same conclusion applies for any additional regular normal factors by linearity of the projection over the normal ring.

## The coefficient cancellation

It remains to project the $K$-preserving action of $R$ on the ideal coefficient itself, including the derivatives of Laurent monomials. This induced map is well defined on ideal cohomology by anticommutation. Its output contains one cubic potential coefficient, since only the quadratic part of $L$ and the linear parts of $f,\beta$ enter. It commutes with $S$ on the remaining strings after projection. Indeed the term of $DR+RD=0$ with one scalar ghost, evaluated on an ideal coefficient, gives this assertion on ideal cohomology. Terms acting on a scalar ghost multiply by the three closed triples just treated. Equivalently all the displayed correction formulas commute with the linear shear $S$.

At $v=-3$ the cubic factor contributes three to $v$, so the metric row is at its root $v=-6$. The highest position two thus requires the coefficient of $y^3$. Use $U,W$ and the complex shear basis of [the transport calculation](TRANSPORT.md). The rational replay gives a representative at position two with no translation letters. The part surviving exterior multiplication by $\Phi$ is
$$
 \frac{C_+^*\wedge C_-^*}{abc^2}
 \left[(dU\wedge dy)(dz\wedge dW)+\frac14(dU\wedge dW)^2\right].
$$
The parentheses are symmetric factors and the basis uses the reflection quotient. For $P=y^3$ one has $L=6\Phi y^2$ and $f=6\Phi y$. Suppress the common factor $\eta\Phi\wedge C_+^*\wedge C_-^*$. The two metric entries are
$$
\begin{aligned}
 (dU\wedge dW,dU\wedge dW)_Q&=-4(4ac-b^2),\\
 (dU\wedge dy,dW\wedge dy)_Q&=4c ,
\end{aligned}
$$
where the pairing includes the determinant of $Q$. The normal derivative is $6\partial_a$ and the field $6y\partial_z$ sends $dz\wedge dW$ to $-6dW\wedge dy$. In the all-negative Laurent row,
$$
 \frac14\,6\partial_a\!\left(\frac1{abc^2}\right)[-4(4ac-b^2)]
   -\frac{6\cdot4c}{abc^2}
 =\frac{24-24}{abc}=0 .
$$
All other positions follow by $S$.

For the long string at $v=-4$ the output metric row is at $v=-7$. Multiply by any of $a,b,c$. Commuting that multiplication past $R$ adds only a cubic coefficient times one of the three triple products, already zero after projection. The multiplied input is at $v=-3$, where the map just vanished. The output is therefore killed by all three multiplications. On the first depth of a Laurent row their joint kernel is zero. This kills the long string and proves the vanishing of the incoming arrow.

Run `python3 -IB transfer.py | cmp - transfer.log` after the [transport replay](TRANSPORT.md). The additional checks use only the Python standard library.
