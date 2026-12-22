# Residual super-Poincaré symmetry on the potential theory

On the flat minimal twist the residual algebra has a ternary operation involving an odd supercharge and two rotations in $\wedge^2 L^\vee$. It is essential already at tree level. Here we derive it directly from the eleven-dimensional super-Poincaré algebra. We then construct a coherent quantum action **conditional on** the local master equation in the [homogeneous scalar-free branch](../curvature-coupling/fourth-order/#orders-and-the-remaining-group). The construction works through each solved order. It does not produce any missing primitive of that equation.

## A test on four inputs

Use the holomorphic translation space $L$, volume $\Omega=dz^1\wedge\cdots\wedge dz^5$ and the frame $e_i=\partial_{z^i}$, $e^i=dz^i$. Write $e^{ij}=e^i\wedge e^j$. The [published residual operations](https://arxiv.org/pdf/2506.02246v3#page=21) in §§4.1–4.2.2 require a check on
$$
 B_1=e^{12},\qquad B_2=e^{13},\qquad B_3=e^{14},\qquad q=e^{25}.
$$
Here the $B_i$ are even rotations and $q$ is a residual odd supercharge in the two-form realization. Alternating $B_1\wedge\iota_z B_2\wedge\iota_z B_3$ gives $6(z^1)^2e^{1234}$. Dualizing by the volume gives a nonzero multiple of $(z^1)^2e_5$. This realizes the nonzero equivariant projection in the proposed third Taylor component, unique up to a scalar. Its Lie derivative on $q$ is the same multiple of $-2z^1 e^{12}$. None of the source brackets listed there acts on this tuple or its subtuples. The stated second Taylor component requires a covector rotation $R$, absent here. Hence the printed list leaves an uncancelled term in the arity-four morphism identity. There is a source Jacobi test too. Replacing the single $q$ by $e^{23},e^{45}$ gives a binary bracket $e_1$. The four-bracket with the three $B_i$ then differentiates the quadratic vector in direction $e_1$, with no compensating term in the list.

## Direct transfer from eleven dimensions

Use Chevalley–Eilenberg (CE) variables. Products of their coefficients use CE parity, independently of exterior products in $L$ or $L^\vee$. The ghosts $A\in\mathfrak{sl}(L)$, $v\in L$, $R\in L^\vee$ and $B\in\wedge^2 L^\vee$ are odd. The ghost $q\in\wedge^2 L^\vee$ is even. Put coefficients in their displayed order. The position vector is $z$. For a covariant exterior tensor $f$, let $f^\sharp=\iota_f\Omega^{-1}$, with contraction by $\alpha\wedge\beta$ meaning $\iota_\beta\iota_\alpha$ on the exterior slots. In particular $\iota_{f^\sharp}\Omega=f$ for four-forms.

First take the cubic coupling $g=1$. Use the [physical exterior-spinor convention](../curvature-coupling/linear/zero.md#constant-terms-and-the-lorentz-pairs). On $L\oplus L^\vee\oplus\mathbb C e_0$ the Clifford operator on $\wedge L$ is
$$
 c(x+\alpha+t e_0)=x\wedge+2\iota_\alpha+t P,\qquad P|_{\wedge^jL}=(-1)^j .
$$
The bilinear form $G$ used here is the Clifford anticommutator, so $G(x,\alpha)=2\alpha(x)$ and $G(e_0,e_0)=2$. For $s$ of exterior degree $j$ set
$$
 (s,t)_S=(-1)^{j(j+1)/2}[s\wedge t]_{\Omega^{-1}},\qquad
 G(\Gamma(s,t),x)=(s,c(x)t)_S .
$$
The bracket extracts the volume coefficient. Each Clifford generator is skew for this alternating spinor pairing, by moving one wedge or contraction through the top coefficient. Thus $\Gamma$ is symmetric and rotation equivariant. Let $U$ be the odd rotation ghost, acting in each indicated representation, $T$ the odd translation ghost and $S$ the even spinor ghost including the twisting value $1\in\wedge^0 L$. In the CE sign convention of the [field differential](../collaboration/cohomology_11d.md) the equations read
$$
 \delta U=U^2,\qquad \delta S=US,\qquad
 \delta T=UT+\Gamma(S,S)/2.
$$
Equivariance gives $\delta^2=0$ and $\Gamma(1,1)=0$.

Impose $S_0=1$, $S_1=S_2=0$ and $T_{L^\vee}=T_0=0$, including their differentials in the defining ideal. The spinor subscripts are exterior degrees. The differential constraints eliminate the trace rotation, the five and ten raising rotations, and the six spinor components of degrees four and five. Their linear coefficients are invertible. Explicitly the trace acts on $1$ by minus one half its trace, raising rotations wedge $1$ into degrees one and two, and $\Gamma(1,S_4+S_5)$ identifies those two degrees with $L^\vee\oplus\mathbb C e_0$, with factors $1/2$ and $-1/2$ respectively. This removes 22 acyclic pairs. More formally, take the constrained coordinates and their differentials as formal coordinates along with the surviving variables. The linear differential in these pairs has the standard contraction on every positive pair degree. Filtering by total polynomial degree gives a quasi-isomorphism on completed CE algebras. The quotient is minimal.

The solution in the quotient is
$$
\begin{aligned}
 T&=v, &
 S&=1+q^\sharp+2(\iota_v B)^\sharp-2(\iota_v R)\Omega^{-1},\\
 U&=\operatorname{spin}(A)+2\iota_B-\iota_R P+w\wedge P+D\wedge, &
 w&=-2(q\wedge B)^\sharp,\qquad
 D=-\iota_R S_3-2\iota_B S_4 .
\end{aligned}
$$
Here $\operatorname{spin}(A)$ extends $A$ by derivation on $\wedge L$, and $D$ is a bivector. Direct top-degree evaluation gives $\Gamma(q^\sharp,q^\sharp)=(q\wedge q)^\sharp$. The covector and real components of $Uv$ cancel $\Gamma(1,S_4+S_5)$, and the degree-one and degree-two components of $US$ vanish by the displayed values of $w,D$.

For clarity, the vector action obtained by commuting with $c$ on ordinary even test inputs is
$$
 Ux=Ax+\iota_x B+R(x)e_0,\qquad
 U\alpha=-A^{\mathsf T}\alpha-2\iota_\alpha D-2\alpha(w)e_0,\qquad
 Ue_0=2w-R .
$$
On ghost inputs the coefficients of $U$ stand first. The covector parts of $U^2x,U^2e_0$ give $\delta B,\delta R$. In particular the latter is $A^{\mathsf T}R+2B_{ij}w^i e^j=-\delta R$ in frame components. The vector part of $U^2e_j$ has components $(A^2)^k{}_j-2D^{ik}B_{ji}+2w^kR_j$. Finally $(US)_3=A S_3+2\iota_B S_5-\iota_R S_4$.

## The resulting brackets and their action

Define the closed two-form $H$ and divergence-free vector field $Y$ by
$$
 H=R(z)B+\tfrac12 R\wedge\iota_z B,\qquad
 \iota_Y\Omega=B\wedge(\iota_z B)\wedge(\iota_z B).
$$
Indeed $\partial\iota_z B=2B$ and $B\wedge B=0$ by odd CE parity. Write $\mathcal L$ for Lie derivative, with the vector coefficient first. The preceding four component calculations give
$$
\begin{aligned}
 \delta R&=-\mathcal L_{Az} R-4g\iota_{(q\wedge B)^\sharp}B,
 &\delta B&=-\mathcal L_{Az} B+R\wedge R/2,\\
 \delta v&=Av+g(q\wedge q)^\sharp/2,
 &\delta q&=-\mathcal L_{Az}q-4\mathcal L_v H,\\
 (\delta A)z&=A^2 z+4g(q\wedge H)^\sharp-4g\mathcal L_v Y .
\end{aligned}
\tag{1}
$$
The vector $v$ is constant, so the last Lie derivative is just differentiation of $Y$ in direction $v$. The last line has trace zero. At unit coupling these are exactly the transferred equations. To check the polynomial dependence, substitute $g=h^6$ with $h$ an indeterminate. Substitution of $hR,h^2 B,h^3 q$ in the unit equations and cancellation of the common monomials gives (1). Thus all identities descend over $\mathbb C[g]$, including at $g=0$, without inverse powers. This identifies the undeformed physical residual algebra at unit coupling and gives its coupling-dependent family.

On field strengths use
$$
 X=v+Az+4gY,\qquad F=q+4H .
$$
Then
$$
 \delta X=-X^a\partial_a X+g(F\wedge F)^\sharp/2,\qquad
 \delta F=-\mathcal L_X F .
\tag{2}
$$
Here $a$ denotes a tangent slot. For the terms beyond the constant and linear coefficients already computed, let $\delta_B$ substitute $R\wedge R/2$ for the differential of $B$, and $\delta_R$ substitute $-\iota_{(q\wedge B)^\sharp}B$ for the differential of $R$, zero on the other generators. The identities needed are
$$
 \delta_B Y=2(H\wedge H)^\sharp,\quad \delta_B H=0,\quad
 \delta_R H=-\tfrac14\mathcal L_Y q,\quad
 Y^a\partial_a Y=0,\quad \mathcal L_Y H=0 .
$$
They are identities of equivariant polynomials. The [exact calculation](residual.py) expands every CE coefficient with $z=e_1$, retaining all five first derivatives in the Lie derivatives. This suffices by transitivity of $\mathrm{SL}(L)$ on nonzero $z$ and polynomial extension to zero. It also checks the last line of (1) from the bivector $D$, the spinor projection for $\delta q$, and $\delta^2=0$ on all generators independently. The new term in $\delta R$ supplies the missing contribution on the four inputs above.

## Transfer of the membrane extension

The [M2 four-cocycle](https://arxiv.org/pdf/2111.03049v1#page=25) in §3.5.2 pairs two spinors and two translations. To see its projection explicitly, write $c_{\mu\nu}=[c_\mu,c_\nu]/2$ in the physical frame, where $\mu,\nu$ are frame labels. In raw Clifford components its CE polynomial is
$$
 \frac1{2!2!}T^\mu T^\nu(S,c_{\mu\nu}S)_S .
$$
The factors count the two identical spinor inputs and the two identical translation inputs. The rotation terms cancel by equivariance. Closure under the supertranslation differential is the Fierz identity
$$
 \Gamma(S,S)^\mu(S,c_{\mu\nu}S)_S=0 .
$$
The [exact calculation](residual.py) checks every coefficient of the quartic polynomial for all 32 commuting spinor coordinates and all eleven components.

The central coordinate is independent of the 22 pairs eliminated above. Its transferred differential is obtained by direct substitution. Both translations are holomorphic. The operator $c_{ij}$ wedges with $e_i\wedge e_j$, so the two spinor degrees must add to three. Only $(0,3)$ and $(3,0)$ survive. Consequently
$$
 (S,c_{ij}S)_S=2q_{ij},\qquad
 \frac1{2!2!}v^iv^j(S,c_{ij}S)_S=\frac12 v^iv^j q_{ij}.
$$
In particular neither $S_4$ nor $S_5$ produces a higher central operation. This is the pullback of [equation (33)](https://arxiv.org/pdf/2111.03049v1#page=19) under (2), since $X(0)=v$ and $F(0)=q$.

There is a numerical distinction between the two printed central generators. With the binary bracket of [equation (37)](https://arxiv.org/pdf/2111.03049v1#page=21), equation (38) writes $4q(v,v')b_{38}$, while equation (33) writes $q(v,v')b_{33}$. A morphism preserving $v,q$ therefore takes $b_{38}$ to $b_{33}/4$. This comparison keeps the two displayed coefficients and the original holomorphic volume. It does not identify the two printed central generators by the identity map.

## Lifting the action to potentials

Use the [tree differential](../collaboration/cohomology_11d.md) in the canonical variables. At the background $\nu=0$, $\mu=X$, the scalar potential $\beta$ and the one-form $\gamma$ obey
$$
 Q\gamma=\partial\beta-\iota_X F,\qquad
 Q\beta=\tfrac12 X^a X^b F_{ab},\qquad F=\partial\gamma .
$$
The density differential vanishes there by zero divergence. The volume-fixed potential theory has the [central three-bracket](https://arxiv.org/pdf/2111.03049v1#page=19) of equation (33). Pull it back by adjoining an odd central ghost $b$ with
$$
 \delta b=\tfrac12 v^a v^b q_{ab}.
$$
This is closed by (1), $\iota_{(q\wedge q)^\sharp}q=0$ and $\partial H=0$. Without the extension no strictly inner lift with these leading terms exists. On two constant translations and one constant two-form the three-bracket need not vanish. The binary source brackets on those inputs are zero and there is no source three-bracket there. The action on fluctuations below descends without a central ghost.

Let $\gamma=\iota_z q/2+4\iota_z H/3$. Then $\partial\gamma=F$. Choose $\beta$ with value $b$ at zero and
$$
 \partial\beta=\delta\gamma+\iota_X F .
$$
The right side is closed by (2). For a closed homogeneous one-form of polynomial degree $m$, its primitive vanishing at zero is its contraction with $z$ divided by $m+1$. Since $Q^2\gamma=0$, the difference $\delta\beta-Q\beta$ is constant in $z$. Its value at zero is zero.

## The curvature insertion and the central equation

Suppose a local solution has [the prescribed orders](../curvature-coupling/fourth-order/#orders-and-the-remaining-group) and [density lifts](../curvature-coupling/third-order/comparison.md#restoring-the-density-without-a-scalar-potential). At order $k\ge1$ the corrections do not involve $\beta$. With $w$ one-form letters they have $3+2k$ ordinary fields, excluding density fluctuations, and
$$
 d=7k+(w+1)/2
$$
holomorphic derivatives on vectors, potentials and densities together. The integer $w$ is positive and odd. The bound applies also to the Euler derivatives after integration by parts. On the background, a first variation can leave at most $3+2k$ ordinary fields, each of polynomial degree at most two. Thus every correction to the Hamiltonian vector field vanishes there for $k\ge2$, since $7k+1>6+4k$.

At $k=1$ the $\mu$ and $\gamma$ Euler derivatives leave four fields. Only $w=1$ and four quadratic entries can survive. Varying the potential leaves four $Y$ factors, which require twelve odd $B$ entries and vanish in ten generators. Varying a vector can give a constant one-form $Q_J\gamma$ with three $Y$ entries and the quadratic part of $\gamma$. Here $J$ is the unit curvature insertion and $Q_J=\{J,-\}$. Replace $\beta$ by $\beta+\lambda\beta_1$ with
$$
 \beta_1(0)=0,\qquad \partial\beta_1=-Q_J\gamma .
$$
The equation for $\gamma$ holds again. The only discrepancy is the order-one scalar
$$
 c=(Q_J\beta)-\delta\beta_1 .
$$
Since $\{I,J\}=0$ for the tree action $I$, the square of $Q+\lambda Q_J$ vanishes at order one. Applying this to $\gamma$ and $\beta$ along the background gives $\partial c=0$ and $\delta c=0$. The first identity uses that the only remaining mismatch enters $Q\gamma$ by $\partial\beta$. The second uses independence of $Q\beta$ and $Q_J\beta$ from $\beta$.

For an exact check of the possible central correction evaluate at $z=0$. The density variation leaves five entries. The independent ghost types below record multiplicities and allow invariant contractions in every possible way.

| $w$ | $d$ | Ghost types at zero |
|---:|---:|---|
| 1 | 8 | $A^2 B^7 R$, $AqB^9$, $vRB^{10}$ |
| 3 | 9 | $A B^6R^3$, $qB^8R^2$ |
| 5 | 10 | $B^5R^5$ |

Indeed $v,Az,Y$ have polynomial degrees zero, one and two. The two parts of $\gamma$ have degrees one and two. At zero the sum of those degrees must equal $d$. Here $\delta$ differentiates ghost coefficients at fixed $z$. In particular $\delta(z^a c_a)=z^a\delta c_a$ for the linear primitive, so it contributes zero at the origin even when $\delta c_a\ne0$.

The component of $\delta$ raising the number of $A$ ghosts by one is the ordinary $\mathfrak{sl}(L)$ CE differential with coefficients in the remaining ghosts. Whitehead vanishing in degrees two and one for finite-dimensional modules removes the two-$A$ terms and then the one-$A$ terms by subtracting coboundaries. The primitive types are $A B^7R$, then $qB^9$ and $B^6R^3$. Equation (1) shows that all newly generated types remain in the table. What remains is special-linear invariant.

There is no invariant of type $B^5R^5$. The top $R$ product is invariant. Any weight-zero monomial in five distinct $B$ entries would be a simple graph on five labels of degree two at each label, hence a five-cycle. A reflection of that cycle is even on vertices and on edges but reverses all five oriented edges. Thus its coefficient is zero. The $vRB^{10}$ space has one invariant since the top $B$ product is invariant. The $qB^8R^2$ space also has one. Indeed for $W=\wedge^2 L^\vee$, it is the multiplicity of $\wedge^2 W$ in $W\otimes W$ because $\wedge^8 W=(\wedge^2 W)^*$ for the special linear group. The exterior square is the irreducible Schur module of shape $(2,1,1)$, appearing once by the exterior Pieri rule.

Order the ten components of $B$ lexicographically. Let $V_B$ be their product and $p$ its directional derivative replacing one $B$ by $q$ with the odd left-derivative signs. Then
$$
 \delta p=-48 (v^a R_a)V_B+\delta_B p .
$$
The coefficient is the negative trace of $B\mapsto 4R(v)B+2R\wedge\iota_vB$ with the translation ghost placed first, namely $-(4\cdot10+2\cdot4)$. The second term spans the $qB^8R^2$ line. It is not closed. For example the coefficient of $R_1 V_B q_{23}q_{45}$ in $\delta\delta_B p$ is $48g$, as checked in the [exterior calculation](residual.py). Thus over $\mathbb C[g]$ every closed linear combination is exact. The proof only divides by a nonzero integer. It supplies a primitive of $c$ regular at $g=0$, with no claim of a separate classification after specializing to zero.

Add this primitive to $\beta_1$. This finishes the background equations without deforming $\delta b$. There are no further changes from this addition since the tree differential depends on $\beta$ only by $\partial\beta$ and all corrections are scalar-free.

## Coherent quantum Ward identities

Denote the resulting holomorphic background by $\alpha$ and the local interaction including the quadratic density term by $A_{\rm loc}$. Write $T_\alpha$ for substitution of $\phi+\alpha$ for the fields $\phi$. Let $h$ be the linear Hamiltonian with $\{h,\phi\}=\delta\alpha$. Use
$$
 A_{\rm loc}^{\alpha}=T_\alpha A_{\rm loc}-h .
$$
Its linear part vanishes by the background equations. The ghost $b$ drops out. It enters the background only by constant translation of $\beta$ and its differential is independent of $b$. A constant translation of $\beta$ changes the integrated density term by a total derivative. Thus the action on fluctuations uses (1) itself.

In the local master equation, substitution commutes with every Wick pairing. Holomorphic position coefficients are inserted before differentiating the outgoing flags. A linear Hamiltonian cannot occur in a positive-loop local contact since its incident edge is a bridge, absent from the cycle forms. Also $\delta h=0$ and $\{h,h\}=0$, the latter because no center differentials are supplied. Finally
$$
 \delta(T_\alpha A_{\rm loc})=\{h,T_\alpha A_{\rm loc}\} .
$$
The mixed tree bracket cancels this term. Therefore the local master equation for the original interaction implies the CE-extended one with differential $d'+\delta$, where $d'=d_{\mathbb R}+\bar\partial$ kills $\alpha$. At each CE degree the polynomial insertions use finitely many derivatives of the tested Fourier expressions. Graphs with no exterior fields vanish by the missing center differentials.

Applying the [heat comparison](scales.md) and restoring the full free differential $d'+Q_{\rm lin}$ gives
$$
 (d'+Q_{\rm lin}+\delta+d_{\rm par})V^\alpha[L]
 +\hbar\Delta_L V^\alpha[L]
 +\tfrac12\{V^\alpha[L],V^\alpha[L]\}_L=0 .
$$
Here $Q_{\rm lin}$ is generated by the quadratic density term, and $d_{\rm par}$ is differentiation in the gauge parameters. The coefficients in residual ghosts are the Ward identities, with their higher homotopies and scale comparison. A one-field graph has to obtain every center differential from that field. The polynomial backgrounds have no real-direction momentum. Consequently the real cycle means vanish and the remaining cycle forms are horizontal under common time scaling, even after the holomorphic momentum derivatives for the backgrounds. They cannot fill all edge time directions. Thus positive-scale contractions generate no linear term either.

This conclusion is conditional on the corresponding local solution at the origin. It applies in particular through the [calibrated third order](../curvature-coupling/third-order/comparison.md), with no assertion of the still required fourth-order primitive.

## What the rotations can test at zero field strength

The higher rotation identities alone cannot remove the possible [degree-seventeen class at weight 25](../curvature-coupling/fourth-order/#relative-and-absolute-obstructions). There is a split injection into the complex with coherent residual symmetry. This statement does not decide whether the ordinary class is zero.

First work on the ordinary polynomial jets of the divergence-free vector and closed two-form, with differential $Q$ from (2). Denote these two fields together by $\phi$ and the background in (2) by $\alpha$. On fluctuations set
$$
 Q^\alpha(\phi)=Q(\phi+\alpha)-Q(\alpha),\qquad
 T_\alpha C(\phi)=C(\phi+\alpha).
$$
The vector field on the right is prolonged to jets by total derivatives. The equalities $\delta\alpha=Q(\alpha)$ imply
$$
 (\delta+Q^\alpha)T_\alpha=T_\alpha(\delta+Q),\qquad
 \left.T_\alpha C\right|_{\text{residual ghosts}=0}=C
$$
for every ghost-independent $C$ in the second equality. The first identity follows on each generator by adding the variation of the background. Evaluation at zero residual ghosts is a chain map since $\delta$ has no constant term. Hence $C\mapsto T_\alpha C$ induces an injection on cohomology. This works before taking relative cochains. The [relative-to-absolute injection](../curvature-coupling/fourth-order/#relative-and-absolute-obstructions) then suffices in degree seventeen. Principal weight is preserved by assigning $-2,-1,0,2/3,1/3$ to $v,q,A,B,R$ respectively. For ordinary jet degree one, the corresponding degrees $1,1,1,1/3,2/3$ make $T_\alpha$ degree preserving and $\delta$ raise degree by one.

On the [positive integrated representatives](../curvature-coupling/fourth-order/STRONG.md) there is an explicit check. The Taylor coefficients $X_j,F_j$ of orders $j$ start at $j=2,1$ respectively. Only
$$
 X_2\longmapsto X_2+4gY_2,\qquad
 F_1\longmapsto F_1+4H_1
$$
change. These inserted jets are constant in position. Substitution commutes with total derivatives, gives no explicit position dependence, and removes $v,A,q$ from the list of ghosts entering $T_\alpha C$. A term with $i$ shifts by $Y_2$ and $j$ shifts by $H_1$ uses $3i+j\le10$ odd $B$ and $j\le5$ odd $R$ entries. Consequently $i+j\le6$, leaving at least six fields from any twelve-input residual. Thus even the absence of a linear term imposes no new condition here.

For a constant two-form $f$ let $D_f$ be the [linear action](../curvature-coupling/fourth-order/#the-ten-constant-two-form-actions) on the fluctuating fields. The coefficient linear in $q=f$ of the extended equation on $T_\alpha C$ is
$$
 \left(D_f-4g\iota_{(f\wedge B)^\sharp}B
                \cdot\frac{\partial}{\partial R}\right)T_\alpha C=0 .
$$
The last operator acts by left differentiation in the odd covector coefficients. It follows directly from $D_f C=0$ and $\delta_R H=-\mathcal L_Yq/4$. Omitting the rotation term here would impose an extra equation unsupported by the residual algebra. In the local master equation the first unsolved coefficient also translates by this rule. All variations of the background multiplying earlier residuals vanish because those residuals are already zero.

Finally write $f=F(0)$ for the ordinary constant-form coordinate of the [support complex](../curvature-coupling/fourth-order/affine/origin.md). On any coordinate localization the translation of an inverse is
$$
 T_\alpha(f_i^{-1})=(f_i+q_i)^{-1}
  =\sum_{\substack{n\ge0\\\text{formal powers of }q_i}}(-q_i)^n f_i^{-n-1}.
$$
Here $i$ labels a two-form component. Use the completion in residual ghosts, so every coefficient is defined in the same localization. Substitution is compatible with every restriction in the augmented Čech complex. The same chain map and retraction therefore apply to ordinary cohomology with support and to its image in polynomial cohomology. A primitive defined only on the puncture can acquire higher pole orders under substitution. The coherent $R,B$ identities supply no automatic extension through the origin. A numerical specialization of $q$ away from zero is a different operation, outside this formal retraction.

~~~sh
python3 -B residual.py
~~~
