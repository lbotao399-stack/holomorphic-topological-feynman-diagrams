# All orders of the rotational lift at the mixed scalar origin

Use $R=q+zy$ and the [mixed adjoint classes](mixed-three.md). In the rotational frame let $\beta$ be a constant three-vector, set $L=\beta\cdot x$, $U=\beta\cdot\beta$, and fix the closed two-form
$$
 F_\beta=dz\wedge dR+dL\wedge dy .
$$
The four-form $F_\beta\wedge F_\beta/2$ gives precisely the infinitesimal rotation about $\beta$ by contraction with the five-dimensional volume. Consider rotation-equivariant divergence-free polynomial vector fields, allowing formal power series in $\beta$. We ask which even adjoint classes at $\beta=0$ admit such a lift preserving $F_\beta$.

For $H=z^pR^s$, $p\ge2$, an exact lift exists if and only if
$$
 \boxed{\displaystyle p-2s\in\{0,2,3,4,\ldots\}.}
$$
Equivalently the liftable Hamiltonians, including the immaterial constants, form the ring $\mathbb C[z^2,z^3,z^2R]$. For every other generator the first unavoidable obstruction can be specified exactly. In the following table the odd class is given up to a nonzero factor after allowing all earlier corrections, and $m\ge1$.
$$
 \begin{array}{c|c|c}
 H&\text{range}&\text{first obstruction}\\\hline
 z^{2m}R^s&s\ge m+1& U^m B_{s-m-1,\,2m+1}\\
 z^{2m+1}R^s&s\ge m& U^m B_{s-m,\,2m}
 \end{array}
$$
Thus each odd row $B_{j,r}$ occurs once, with exponent $\lfloor r/2\rfloor$. The [explicit example](mixed-curvature.md) obtains the coefficient $-35/9$ at $m=1,s=2$ in the first row. The result classifies the linear vector lift on this fixed family of two-forms. It does not prove vanishing or nonvanishing of the quantum master obstruction.

## Reduction to a polynomial derivation

If $V$ preserves $F_\beta$, then $\iota_V F_\beta=dG$ by the polynomial Poincaré lemma. Choose the primitive equivariantly. Invariants of the two rotational vectors $x,\beta$ are polynomials in $q,L,U$, so $G$ depends on $z,R,y,L,U$. For real $\beta\ne0$ the axis of rotation is fixed by the stabilizer of $\beta$ and $V$ is tangent to it. Its equation in these invariants is
$$
 L^2=2U(R-zy).
$$
Polynomial identities verified on this real axis for variable real $\beta$ extend to the indicated quotient ring. The kernel of the restricted two-form on the three-dimensional axis contains
$$
 \mathcal D=U\partial_z+Uy\partial_R-Uz\partial_L+L\partial_y .
$$
Indeed $\iota_{\mathcal D}F_\beta=d\big(U(R-zy)-L^2/2\big)$ at fixed $\beta$. Hence $\mathcal D G=0$ on the axis.

In the quotient use the unique representative $G=A+LB$ with $A,B$ polynomial in $z,R,y,U$. Write $D_z=\partial_z+y\partial_R$, where the displayed derivatives use independent $z,R,y$. Then
$$
 \mathcal D G=U C+L E,\quad
 C=D_z A-zB+2(R-zy)B_y,\qquad E=A_y+U D_z B .
$$
The equations are $C=E=0$. Conversely for such a solution set
$$
 Vz=A_R+LB_R,\qquad Vy=-B,\qquad
 Vx^i=B_y x^i-\beta^i D_z B .
$$
One has $VR=-A_z-LB_z+C$ and $VL=L B_y+A_y-E$. In particular
$$
 \iota_V F_\beta=dG-C\,dz-E\,dy,\qquad
 \operatorname{div}V=\partial_R C .
$$
The divergence follows from differentiating $B_y x^i$ and using $x\cdot x=2q$. This proves sufficiency. It also identifies approximate lifts. Preservation modulo $U^n$ by the displayed vector follows from $C,E=0$ modulo $U^n$. Conversely a lift through degree $2n-1$ in $\beta$ gives an invariant primitive to that order. On an axis $\beta=\epsilon e_3$ one has $L=\epsilon x^3,U=\epsilon^2$, and $\mathcal D$ in the spatial axis coordinates is divisible by $\epsilon$. Thus $\mathcal D G$ vanishes through degree $2n$ in $\epsilon$. Its even and odd parts separately show that $C,E$ are divisible by $U^n$.

At $U=0$ the even kernel consists of the constants and the even adjoint Hamiltonians. Indeed $A_y=0$ gives $A=H(z,R)$ and the solution for $B$ is minus the $y$ component of the [polynomial lift](mixed-three.md#even-cycles-and-their-lift). The cokernel is represented by $(C,E)=(q^j y^r,0)$ for $j\ge0,r\ge2$. First remove $E$ by integrating in $y$ at fixed $z,R$. In the remaining equation the operator on $B$, expressed in $q,y,z$, is
$$
 2q\partial_y-z(1+2q\partial_q).
$$
Its quotient has the relation
$$
 z q^j y^r=\frac{2r}{2j+1}q^{j+1}y^{r-1},
$$
leaving $q^j y^r$ with $r\ge0$. The denominator here is $2j+1$ for the raw residual $C$. The divergence correction below converts this quotient to the odd adjoint quotient, whose denominator is $2j+3$. The remaining $D_z H$ removes exactly $r=0,1$. In fact on $z^p R^s$ it equals $p z^{p-1}R^s+s z^p y R^{s-1}$.

For a residual $C=U^n q^j y^r$ to leading order and $E=0$, the displayed vector has divergence $U^n j q^{j-1}y^r$. Correct this by adding $-U^n j q^{j-1} y^{r+1}\partial_y/(r+1)$, with zero correction at $j=0$. The resulting odd potential at this order is
$$
 q^j y^r-\frac{j}{r+1}z q^{j-1}y^{r+1}
     =\frac{1}{2j+1}q^j y^r
$$
in the odd adjoint quotient. The multiplication of row $j$ by $1/(2j+1)$ intertwines these two relations. This confirms that the indicated polynomial obstructions give nonzero odd adjoint classes.

## The exact invariant ring

Set
$$
 K=L+\frac{z^2}{2},\qquad J=Uy-zL-\frac{z^3}{3},\qquad
 M=z^2R+\frac{L}{3}(8R+zy)-\frac32 U y^2 .
$$
All three are annihilated by $\mathcal D$ on the axis and satisfy
$$
 8K^3-9J^2=6UM .
$$
After inverting $U$ the coordinates $z,K,J$ are free and $\mathcal D=U\partial_z$ at fixed $K,J$. Thus the kernel after localization is $\mathbb C[U,U^{-1},K,J]$. The relation writes every invariant there as a linear combination over $\mathbb C[U,U^{-1}]$ of $K^i J^b M^s$, $b=0,1$. The images at $U=L=0$ are
$$
 2^{-i}(-1/3)^b z^{2i+3b+2s}R^s .
$$
They are linearly independent, since the parity of the $z$ exponent fixes $b$, after which $i,s$ are determined. Consequently a polynomial invariant cannot require a negative power of $U$ in this expansion. Clearing the largest denominator would otherwise give a nontrivial zero combination at $U=L=0$. This proves
$$
 \ker\mathcal D
   =\mathbb C[U,K,J,M]/(8K^3-9J^2-6UM)
$$
in the axis ring and gives the stated liftability criterion. It also applies to formal lifts of homogeneous generators. The weights on $(z,R,y,L,U)$ given by $(1,2,1,2,2)$ preserve homogeneity of the equations, so one may project any formal lift to the finite polynomial degree of the initial monomial.

## The induced Hamiltonian bracket

For two polynomial lifts the primitive of the vector bracket is $V_{G_1}G_2$ modulo constants, by Cartan's formula. Restriction to the axis is well defined since the lifts are tangent to it. On axis Hamiltonians the resulting bracket obeys
$$
 \{K,J\}=-U,\qquad \{K,M\}=3J,\qquad \{J,M\}=4K^2 .
$$
Indeed the lift of $K$ is $-\partial_y$ in the spatial coordinates, so it sends $J$ to $-U$. The other brackets follow from the cubic relation and the derivation rule. Thus after inverting $U$ the quotient on axis Hamiltonians is the full polynomial planar Hamiltonian algebra, with constant bracket $-U$ on the displayed coordinate pair. At $U=0$ the bracket is the restriction of the mixed adjoint bracket to $\mathbb C[z^2,z^3,z^2R]$. The statement concerns the image on axis Hamiltonians modulo constants, without any assertion that fields acting trivially on that image are absent.

## A bound on the order of lifting

Let $H=z^pR^s$ be nonliftable and $m=\lfloor p/2\rfloor$. Suppose $C,E$ are divisible by $U^n$. In addition to the preceding polynomial grading use weights $(1,4,3,2,0)$ on $(z,R,y,L,U)$. Both equations are homogeneous with appropriate output shifts, so take $G$ of bidegree $(p+2s,p+4s)$. Fix $K=1/2$, restrict to $y=0$, and form
$$
 f(z)=U^sG\!\left(z,\frac{(1-z^2)^2}{8U},0,\frac{1-z^2}{2},U\right).
$$
For a term $z^i R^j L^b U^k$ remaining at $y=0$, subtraction of the two gradings gives $j-k=s$. Thus $f$ is independent of $U$, has degree at most $p+4s$, has parity $p$ and vanishes to order exactly $2s$ at both $1,-1$. The leading term there comes from $H$, since every additional $L$ or $U$ gives higher vanishing.

Put $Y(z)=z^3/6-z/2$, so $J=Y(z)$ on this section. We claim that
$$
 \left(\frac{1}{Y'(z)}\frac{d}{dz}\right)^i f(z)
   \quad\text{is polynomial for }0\le i\le s+n .
$$
To prove this choose two nearby real preimages $z_-,z_+$ of the same $J$ near $z=1$, writing $J=Y(1)+w^2$ for small $w>0$. Take $U=w^2$ and use the characteristic with fixed $K,J$ between them. Its coordinates are
$$
 L=(1-z^2)/2,\qquad y=(J-Y(z))/U,\qquad R=zy+L^2/(2U).
$$
Here $L$ is bounded by a constant times $w$, the interval length is bounded by a constant times $w$, and $R,y$ stay bounded. Along the characteristic,
$$
 \frac{dG}{dz}=C+(L/U)E .
$$
The difference of the endpoint values is therefore bounded by a constant times $w^{2n}$. Multiplication by $U^s$ gives vanishing through all powers below $2s+2n$ in $f(z_+)-f(z_-)$. The same argument at $z=-1$ uses $Y(-1)-w^2$. In the local square-root coordinate for $Y-Y(\pm1)$ all odd powers of $f$ below degree $2(s+n)$ consequently vanish. Taking $i\le s+n$ derivatives in $Y$ produces no pole at either endpoint. These are the only possible finite poles, proving the claim.

Write $D_Y=(Y')^{-1}d/dz$. The polynomial $D_Y^{s+n}f$ cannot vanish identically. Otherwise $f$ is a polynomial in $Y$ by repeated integration on $(-1,1)$. Its zeros at the distinct critical values $Y(1),Y(-1)$ have multiplicity at least $s$, and its parity requires degree in $Y$ at least $2s+(p\bmod 2)$. The bound on $\deg_z f$ would force $p\ge2s+3(p\bmod2)$, contrary to nonliftability.

Now $D_Y^{s+n}f$ has degree at most $p+s-3n$. If $n>p/2$, this degree is strictly less than $s-n$. For $s\le n$ this is already impossible. Otherwise it is also impossible by the following orthogonality identities:
$$
 \int_{-1}^1
   \big(D_Y^{s+n}f\big)(z)\,
     Y(z)^j \big(1/9-Y(z)^2\big)^n\, dY(z)=0,
 \qquad 0\le j<s-n .
$$
Indeed integrate by parts $s+n$ times. In boundary terms with fewer than $n$ derivatives on the weight the weight vanishes. In all others fewer than $s$ derivatives in $Y$ act on $f$, so this factor vanishes. The final derivative of the weight with its monomial is zero by degree. The identities are valid because all intermediate derivatives of $f$ are polynomial in $z$. Take real coefficients by taking the real part of a lift if necessary. Since $Y$ is strictly monotone on $(-1,1)$ and the weight is positive inside, a nonzero polynomial of degree below $s-n$ cannot satisfy these identities. Multiplying by the polynomial in $Y$ with a simple root at every sign change would give a nonzero integral of fixed sign. This proves $n\le m$.

## Exact order and the individual blocks

At order $U^l$ the two gradings force the only possible cokernel term to have
$$
 j=p+s-1-3l,\qquad r=1+4l-p .
$$
For $l<m$ a term is absent unless $j\ge0,r\ge2$. If present it is removable by induction on $m$. Set
$$
 p'=p-4(m-l),\qquad s'=s+m-l,\qquad m'=2l-m .
$$
Then $p'$ has the original parity, $m'=\lfloor p'/2\rfloor\ge1$, and the same odd row is the first obstruction of $z^{p'}R^{s'}$ at order $U^{m'}$. Its nonzero coefficient is available by induction, since the displayed $j$ is nonnegative. Multiplying the lower approximate lift by $U^{m-l}$ gives its first obstruction at precisely $l$. Subtract a multiple of that lift, then solve the remaining order-$l$ image terms by the $U=0$ calculation. This removes all orders below $m$, with vacuous induction for $m=1$.

At $l=m$ the permitted odd row is the one in the statement. Its coefficient cannot be removed, since the preceding bound excludes a lift modulo $U^{m+1}$. This proves the exact order. Equivalently at each fixed second grading the nonunit blocks of the polynomial map $(A,B)\mapsto(C,E)$ have entries $U^{\lfloor r/2\rfloor}$ indexed by the odd rows. Indeed take as domain generators the approximate lifts just constructed and the exact lifts of the kernel, supplemented by a complement to the kernel modulo $U$. For each obstructed generator divide its image by the indicated power of $U$ to obtain the corresponding target generator. Together with the images of the complement these form a basis modulo $U$, since each odd row occurs once. The basis changes are invertible over the polynomial ring because they are homogeneous in the first grading with $U$ of positive degree and have invertible constant diagonal blocks.

The [independent check](mixed-rotation.py) verifies the invariant relation and computes the ranks over $\mathbb Q$ of the original polynomial maps modulo $U^n$ for second weights $0$ through $42$, through one order beyond the largest predicted exponent at each weight. In each case the cokernel dimension is the sum of $\min(n,\lfloor r/2\rfloor)$ over $4j+3r=w-1$, $j\ge0,r\ge2$, where $w$ is the second weight of $A$.

~~~sh
python3 -IB mixed-rotation.py | cmp - mixed-rotation.log
~~~
