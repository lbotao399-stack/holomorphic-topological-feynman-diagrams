# The adjoint bracket at the mixed rank-three common factor

Use the [rank-three frame](../curvature-coupling/fourth-order/pencils/RANK3.md) at $l=1,t=0$, with
$$
 q=\tfrac12\sum_{\substack{1\le i\le3\\\mathrm{horizontal\ coordinates}}}(x^i)^2,
 \qquad R=q+zy,\qquad A=dz\wedge dR .
$$
The transverse quadratic has rank three, and the full pencil has map rank four. In the full adjoint complex of $E(5|10)$ with differential $[A,-]$, the even homology is the Hamiltonian algebra
$$
 H=z^pR^s,\qquad p\ge2,\ s\ge0,\qquad
 V_H=H_R\partial_z-H_z\partial_R .
$$
Here the derivatives are the planar derivatives at fixed $z$ or $R$. The odd homology is abelian with representatives
$$
 B_{j,r}=dz\wedge d(q^j y^r),\qquad j\ge0,\quad r\ge2 .
$$
For the rising factorial $(a)_m=a(a+1)\cdots(a+m-1)$ with $(a)_0=1$, identify the odd class with
$$
 B_{j,r}\longmapsto
    \frac{(3/2)_j\,r!}{(3/2)_{j+r}}\ z^{-r-1}R^{j+r+1/2}.
$$
The even action is $V_H$ on these Laurent monomials followed by discarding all powers of $z$ greater than $-3$. The half powers are formal. For $H=z^p R^s$ the output indices are $(j+s+p-2,r+1-p)$, and the coefficient before converting back from the normalized Laurent monomials is
$$
 -s(r+1)-p(j+r+1/2).
$$
This computes the induced binary bracket. It does not assert formality of the nonlinear jet complex.

## Even cycles and their lift

Write a divergence-free vector as $V=a\partial_z+Y$ with $Y$ horizontal in $(x,y)$, and let $b=VR$. Preserving $A$ gives $da\wedge dR+dz\wedge db=0$. Inverting $z$ and using coordinates $(z,R,x)$ proves that $a,b$ are functions of $z,R$ and $a_z+b_R=0$. A lowest negative power of $z$ in either coefficient would give a nonzero polynomial in $q$ upon clearing the denominator and setting $z=0$. Therefore $a,b$ are polynomial in $z,R$. Write $a=H_R$ and $b=-H_z$ by planar polynomial integration.

A cycle with $a=b=0$ is exact. Indeed the horizontal coefficients of $d_h R$ are the regular sequence $x^1,x^2,x^3,z$, where $d_h$ differentiates in $(x,y)$. A horizontal form $\gamma$ of degree two or three with $d_h\gamma=d_h R\wedge\gamma=0$ equals $d_h R\wedge d_h\lambda$. To see this, Koszul exactness writes it as $d_h R\wedge\beta$. Apply the same claim to $d_h\beta$, of polynomial degree two lower, then the horizontal polynomial Poincaré lemma to the corrected closed $\beta$. Apply the result in degree three to the contraction of $Y$ with horizontal volume. The total closed two-form $d\lambda$ gives the required boundary, with its sign fixed by orientation.

Average a lift of $(a,b)$ over the three-dimensional rotations. Its $x$ component is $u E_x$, where $E_x$ is the Euler vector field of the three $x$ variables. In coordinates $(z,R,q)$ the radial volume density is proportional to $q^{1/2}/z$. Since $a_z+b_R=0$ and $Vq=2qu$, divergence gives
$$
 3u+2q\,\partial_q u=a/z .
$$
At fixed $z,R$ the only polynomial solution in $q$ over the localization is $u=a/(3z)$. Thus
$$
 Vz=H_R,\qquad
 Vx^i=\frac{H_R}{3z}x^i,\qquad
 Vy=\frac{-H_z-yH_R-2qH_R/(3z)}{z}.
$$
Writing $H=\sum_{p\ge0}z^pH_p(R)$, polynomiality of $u$ gives constant $H_0$, which is immaterial. Polynomiality of $Vy$ gives $H_1(q)+2qH_1'(q)/3=0$, so $H_1=0$. Conversely every $H$ divisible by $z^2$ gives a polynomial lift. This lift preserves brackets by uniqueness among rotationally invariant lifts, and no nonzero planar field is exact, since the wedge with $A$ gives only tangent fields.

## The odd quotient

For an odd cycle the horizontal degree-two part is closed and killed by $d_hR\wedge$. The degree-two argument above allows its removal by the $z$ component of a vector, correcting the vector's divergence in $y$. The remainder is $dz\wedge dP$. Functions of $z$ in $P$ give zero.

First divide by the boundaries from horizontal divergence-free fields. Their potentials are spanned by the rotations on the three $x$ variables and
$$
 (x^i\partial_y-z\partial_{x^i})h .
$$
Indeed a divergence-free horizontal field is a sum of curls by horizontal polynomial exactness, and its action on $R$ gives these expressions. Quotienting by the rotations leaves just the rotation averages. In averaging the other three images one need only apply the three operators to components $x^i g(q,y,z)$ of an equivariant vector, then sum. The relation is
$$
 z q^j y^r=\frac{r}{j+3/2}q^{j+1}y^{r-1},
$$
with zero right side for $r=0$. All multiples of this relation by powers of $z$ occur. They have distinct leading positive-$z$ monomials and exhaust them, leaving the free vector-space basis $q^j y^r$.

A further vector preserving the horizontal reduction has $a=a(z,R)$. For $a=z^iR^s$ choose its only other component to be
$$
 Vy=-\int_0^y\partial_z\bigl(z^i(q+zt)^s\bigr)\,dt
$$
at fixed $q,t$. The resulting potential is
$$
 VR+\int_0^R a_z(z,v)\,dv
  =\frac{z^{i-1}}{s+1}\left(R^{s+1}+(i-1)q^{s+1}\right).
$$
At $i=0$ the numerator is divisible by $z$. Reduction gives a nonzero multiple of $q^s y$ for $i=0$ and of $q^{s+1}$ for $i=1$, since all reduced coefficients are positive. At $i\ge2$ every term vanishes by the displayed relation. Together with the constant potential this removes exactly the rows $r=0,1$. The representatives left all have a factor $dz$, so their odd bracket is zero.

## The even action on the odd quotient

For rotation invariant $P=P(z,q,y)$ introduce the polynomial moment, initially evaluated at $z,R>0$,
$$
 L(P)=\frac32\int_0^{R/z}(R-zy)^{1/2}P(z,R-zy,y)\,dy .
$$
Direct integration gives
$$
 L(z^i q^j y^r)=
 \frac{(3/2)_j\,r!}{(5/2)_{j+r}}
 z^{i-r-1}R^{j+r+3/2}.
$$
Thus the odd identification is $(2/3)\partial_R L(P)$ followed by the stated truncation. It respects the horizontal relation, and the two removed rows truncate to zero.

Take $P=q^j y^r$ with $r\ge2$ and use the polynomial lift $V$ of $H$ above. To remove the horizontal part of the Lie derivative of $dz\wedge dP$, use the divergence-free vector $W$ with
$$
 Wz=-a_R P,\qquad Wx^i=0,\qquad
 Wy=\int_0^y\partial_z\bigl(a_R(z,q+zt)P(z,q,t)\bigr)\,dt .
$$
The derivative under this integral is at fixed $q,t$. The form remaining after subtraction of $\mathcal L_W A$ has potential
$$
 C=VP+a_zP-WR .
$$
This follows by expanding $da\wedge dP+d(a_RP)\wedge dR=dz\wedge d(a_zP)$.

The radial density in $(z,R,y)$ is a constant multiple of $(R-zy)^{1/2}$. Integrate the divergence of $PV$ and of $W$ in $y$. The upper flux vanishes by the vanishing density there, and the lower flux vanishes by $P|_{y=0}=Wy|_{y=0}=0$. Consequently
$$
 L(VP)=a\partial_z L(P)+b\partial_R L(P),\qquad
 \partial_R L(WR)=\partial_z(a_R L(P)).
$$
Differentiating $L(C)$ in $R$ and using $a_z+b_R=0$ now gives
$$
 \partial_R L(C)=(a\partial_z+b\partial_R)\partial_R L(P).
$$
The equality of Laurent expressions follows on the algebraic side from the explicit integrals. The discarded powers of $z$ are stable under every $p\ge2$, proving the action.

## Positive jets

The positive-jet comparison uses the $22$ regular normal equations of the rank-three frame. After their elimination it retains precisely the adjoint classes of principal cost at least two. In the vector row this means $p+2s\ge4$, since the Taylor order of a vector is $p+2s-2$. In the odd row the only excluded class is $B_{0,2}$, which gives the normal parameter $t$ up to the factor $1/2$. The omitted vector classes $H=z^2,z^3$ give respectively $-2\partial_y,-3z\partial_y$.

Under the coordinate weights $S=(2,3,1)$ on $(x,y,z)$ with the half-volume shift on forms, write $e$ for principal cost minus one. Then
$$
 \begin{array}{c|cc}
   & e & S\\\hline
 z^p R^s & 2p+4s-7 & p+4s-5\\
 B_{j,r} & 4j+2r-4 & 4j+3r-4
 \end{array}
$$
In particular $2S-e$ is $1$ modulo four for the vector row and zero modulo four for the odd row. These weights and the bracket are input to the higher filtered calculation. They do not by themselves imply support vanishing.

[Replay](mixed-three.py) compares the polynomial brackets and quotient reductions directly with the Laurent action.
