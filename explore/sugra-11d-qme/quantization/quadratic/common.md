# Common-factor quadratic jets with regular critical points

Again impose $f=A=0$ and write $H=F_2$. This time let
$$
 H=dz\wedge dR
$$
for a linear coordinate $z$ and a homogeneous cubic $R$, defined modulo $z^3$. Use four complementary coordinates $x$. Require that the four horizontal derivatives of $R(0,x)$ have no common nonzero zero, and that all critical points of $R(1,x)$ are nondegenerate. These conditions are independent of the choices of the complementary coordinates, the generator of the line, and the representative of the cubic. Denote this locus by $\mathcal C$. It is the open of common factors considered in [the restriction theorem](common-image.md).

The adjoint complex of $H$ has no vector homology. The supported comparison has four passive constant-form directions, nine passive first-form directions and a translation residue of degree ten. In particular, the absolute classes on the open and the restrictions of global classes have different tests.

## Division

The entries of $d_x R$ form a regular sequence in the five-variable polynomial ring. Setting $z=0$ already gives a zero-dimensional complete intersection in the four other coordinates. Consequently if $\beta$ is a horizontal form of degree two or three with
$$
                d_x\beta=d_xR\wedge\beta=0,
$$
then $\beta=d_x R\wedge d_x\eta$. Indeed the Koszul sequence gives $\beta=d_x R\wedge\gamma$. Apply the same assertion by induction to $d_x\gamma$, which has polynomial degree three lower. If $d_x\gamma=d_xR\wedge d_x\rho$, then $\gamma+\rho\,d_xR$ is horizontally closed and hence horizontally exact. Similarly a polynomial $p$ satisfying $d_xR\wedge d_xp=0$ belongs to $\mathbb C[z,R]$. Write $d_xp=c\,d_xR$, apply induction to $c$ and integrate in $R$.

Write $W_j,V_j$ for the form and vector test spaces of [the pencil calculation](adjoint.md#ranks-and-geometry-of-the-open). For $B\in W_j$ with $B\wedge H=0$ apply division to its horizontal part, then use horizontal exactness on the remaining form with factor $dz$. This gives
$$
 B=du\wedge dR+dz\wedge dv,\qquad
      \deg u=j-1,\qquad \deg v=j+1,                              \tag{1}
$$
where negative degree means zero. The kernel consists precisely of
$$
                 (u,v)=(h_R,-h_z),\qquad h\in\mathbb C[z,R]
$$
of weighted degree $j+2$ with weights one and three. Indeed wedging the zero variation with $dR$ or $dz$ puts $u,v$ in this polynomial ring and the remaining equation is $u_z+v_R=0$.

## Volume condition at a critical point

Let $Y$ preserve $H$ and the volume. Then $(Yz,YR)=(h_R,-h_z)$ as above. Translate $x$ by a constant multiple of $z$ to center a critical point of $R(1,x)$ at zero and subtract its value times $z^3$. Denote the new cubic by $t$. The ordered variables $z,t$ are again area coordinates and the vector induces $(a,c)=(h_t,-h_z)$ in them with a polynomial Hamiltonian.

At $z\ne0$ use a formal Morse coordinate change $x=z\Psi(y)$ with
$$
        t=z^3 q,\qquad q=\tfrac12\sum_{i=1}^4 y_i^2 .
$$
The sum uses orthogonal axes for the critical Hessian. Such $\Psi$ is invertible and independent of $z$, by applying the formal Morse lemma to the centered function at $z=1$. The volume becomes $z^4 J(y)\,dz\,d^4y$ with $J(0)\ne0$. In the new variables the horizontal part $B$ of the vector obeys
$$
   Bq=c/z^3-3qa/z,\qquad
   \partial_z(z^4 Ja)+z^4\operatorname{div}_y(JB)=0
$$
at fixed $y$. Average each homogeneous coefficient over orthogonal rotations of the $y$ axes. The average of $J$ is a series $J_0(q)$ with nonzero constant, and the average of $JB$ is $g(z,q)y$. Then $2qg=J_0(q)Bq$ and
$$
      4g+2q\partial_q g=q^{-1}\partial_q\big(q J_0(q) Bq\big).
$$
Thus $(a,Bq)$ preserves the density $z^4 qJ_0(q)$ in the two variables $z,q$. On changing to $z,t$, this becomes
$$
       \rho=z^{-2}t J_0(t/z^3),\qquad
       h_t\partial_z\rho-h_z\partial_t\rho=0 .
$$
For a nonconstant homogeneous Hamiltonian take its lowest $t$ term $c_0 z^b t^m$. The coefficient of $z^{b-3}t^m$ is $-(2m+b)c_0 J_0(0)$, nonzero. Hence $Yz=YR=0$. The horizontal three-form obtained by contracting $Y$ into the horizontal volume is closed and killed by $d_xR\wedge$. Division now gives $Y=(H\wedge d\eta)^\sharp$ up to orientation. This proves the vector assertion, including absence of any vector kernel in orders zero and one.

## Geometry of the open

Let $K_j=\ker(H\wedge-:W_j\to\Lambda^4)$. The dimensions from (1) are
$$
  \dim K_j=\binom{j+3}{4}+\binom{j+5}{4}
                        -1-\lfloor (j+2)/3\rfloor .
$$
In particular $\dim K_0=4$, $\dim K_1=14$, $\dim K_2=38$. The regular locus has a unique common line of factors. Indeed the four entries of the horizontal gradient are linearly independent by regularity, so the values of $H$ span the four-dimensional space of forms with factor $dz$. The line varies regularly by the constant-rank kernel for wedging with $H$.

Over a line in the projective space of covectors the cubic is free modulo the pure cube, with its compensating line factor. This gives $4+34=38$ parameters. The differential of the parameterization is exactly (1) at $j=2$. The tangent space of the scheme $H\wedge H=0$ has dimension thirty-eight there, so the same smoothness argument as in [the regular pencil](adjoint.md#ranks-and-geometry-of-the-open) makes $\mathcal C$ open in this scheme, with sixty-seven regular normal equations. Both regularity conditions are open. The gradient ideal on the chart $z=1$ has length $2^4=16$ by the four quadratic equations with no zero at infinity. Nondegeneracy is nonvanishing of the discriminant of this finite algebra. The conditions hold for $R=\sum_{i=1}^4(x_i^3/3-z^2 x_i)$ in the given four coordinates.

The space $\mathcal C$ is affine. The barycentre of the sixteen critical points on $z=1$ is regular, by the trace of multiplication by the four coordinates divided by sixteen. It specifies a line of vectors complementary to $z=0$ independently of the frame. Thus the base of line and complement is the affine variety of rank-one idempotents, given by $P^2=P$, $\operatorname{tr}P=1$. Locally over a frame of this base take the affine cubic space modulo the pure cube, invert the two regularity equations and impose zero barycentre. More explicitly the first equation inverted is the gradient resultant at infinity. Over this principal open the critical-point algebra is finite locally free. The determinant of its trace pairing is a section of a line bundle there, trivial since a localization of a polynomial ring is factorial. Inverting it gives the second open. The barycentre condition is then closed. This construction in frames is the given morphism to the idempotent space, hence an affine morphism. Use the barycentre line also to choose $R$ vanishing on that line.

## Comparison with supported cochains

Take the ambient open $\mathcal U$ obtained by removing from $W_2$ the complement of $\mathcal C$ in the zero scheme of $H\wedge H$. Use derived sections on this open. Put $S_j=K_j/\mathcal L_{V_{j-1}}H$, with the order convention of the pencil calculation. By vector exactness these are vector bundles of constant rank. Here $S_0$ has rank four and $S_1$ rank nine. Let $M_{\mathcal C}$ consist of regular functions over $\mathcal C$, Laurent coefficients in $S_0,S_1$ with support shifts four and nine, and polynomials in the $S_j$ for $j\ge3$. A parameter of order $j$ has degree one and weight $2j-1$, with the convention that the base $H$ has order two. Then
$$
 H^d_{f,A}(\mathcal U)_P
       \cong\bigoplus_{l\ \text{linear-field degree}}
               H^l(\mathfrak{sl}_5)\otimes
                (M_{\mathcal C}^{d-10-l}{}_P)^{SL_5}.           \tag{2}
$$

Here are details of the changes to [the filtered comparison](comparison.md#filtered-comparison). Use equivariant lifts (1) of the passive coordinates $B_j\in S_j$ for $j=0,1$ and $j\ge3$. Choose $u_0=u_1=0$. For $j\ge3$ one can also take $u_j=0$ modulo vector variations. Indeed prescribe $Yz=u_j$ and choose a horizontal component cancelling its divergence by polynomial antidifferentiation. Subtracting the Lie derivative of $H$ leaves only a variation of $R$. Thus every lift can be taken with $u_j=0$. The quotients split regularly and equivariantly as in [the pencil case](comparison.md#a-nonlinear-map), using affineness. Use the same translation variable $s$ and ghosts $\tau,\omega$. Substitute
$$
     X=\tau+\omega Z,\qquad
     F=dz\wedge d\Big(R+\sum_{j=0,1,3,4,\ldots} v_j\Big)(Z-s).
$$
Each $v_j$ has spatial degree $j+1$ and transforms oppositely to the generator $z$ of the line. The differential is again the affine action, so the chain identity holds before any linearization. The support pulls back to $s=B_0=B_1=0$. At first order the two supported Taylor coefficients are represented by $B_0$ and $B_1-\partial_s H$, where the latter derivative takes all five translation directions. The statement on the support ideal follows by an invertible block of eighteen coordinates and formal inverse substitution.

Apply the same signed count $N$ outside the quadratic Taylor coefficient. After the $H\wedge H$ Koszul calculation, six constant and twenty-six linear form directions pair with vector letters of orders two and three. The corresponding thirty-two Čech descents preserve the count to leading order by those pairings. The remaining comparison is the translation residue, and all further vector slots contract by the preceding calculation. The argument applies on every coordinate chart with an invertible block of eighteen coordinates and on their intersections. The count is bounded by $P-3d$ as before. Finite Čech totalization yields the global comparison since the maps came from one substitution of fields. The target has affine base $\mathcal C$, so taking global sections, the translation residue and then linear Lie algebra cohomology gives (2).

A relative calculation on the same open gives only the term $l=0$. To see this on invariant sections use the [affine-space resolution](../hessian-transgression.md#an-equivariant-model-on-the-open) of $\mathcal U$ with equations in $H$ alone. Give its auxiliary variables count zero, including their independent horizontal differentials. At the first step one has the same Koszul equations. At the second step the auxiliary affine de Rham differential accompanies the linear action of $H$. Indeed horizontal variation of $H$ uses two positive-count letters, so the curvature and the corrections to horizontal differentiation of the auxiliary relation are later terms. Auxiliary de Rham comparison over the affine $\mathcal C$ leaves its ordinary sections. Taking invariants is exact in this model. The resulting page has only odd $d-P$, by the thirteen passive simple poles and the degree-ten translation shift. Thus all later relative differentials vanish. In particular the relative group in physical obstruction degree vanishes. The [global restriction calculation](common-image.md) addresses the absolute groups as well.
