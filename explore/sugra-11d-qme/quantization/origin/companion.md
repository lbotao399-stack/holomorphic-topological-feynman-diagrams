# Higher normal forms over an invertible three-space pencil

For $T=2k-3$, $k\ge7$, consider the [absolute supported obstruction group](README.md) of weight $5T$ in degree $T+12$. Split the coordinates into a normal three-space $y$, with volume $\nu_3$, and a plane $p,q$. Let $Y(y)$ be any formal divergence-free field vanishing at zero with invertible linear part $M$. Use the full odd planar Hamiltonian field $x$ and all normal translations and linear changes of frame. The normal form $\iota_Y\nu_3$ has arbitrary higher Taylor terms.

We prove that **at $k=7,8$ every global supported class restricts to zero on this family**, in the precise sense of (1) below. At every $k\ge7$ we give a selection rule for its first nonzero coefficient. The proof needs regularity of the class before restricting the linear term to invertible matrices. It uses two features of the full five-dimensional differential. A mixed two-form compensates the action of a normal coordinate change on the planar Hamiltonians, and the only error in this compensation is the planar translation area.

## Restriction and residue

Write $v$ for the three normal components of the constant form $f$, identified with a vector by $\nu_3$. First use the inclusion of supports $\{f=0\}\subset\{v=0\}$. Thus the other seven constant-form coordinates become ordinary variables. On augmented localization complexes this is the projection retaining the charts in $v$ only. On the all-negative Laurent row one must first make the [finite Čech lift](../zero-first/origin.md#the-connecting-map-on-representatives). In particular this produces finite poles in $v$, and polynomial dependence on the other jets.

Introduce an even normal shift $s$, an odd translation $\tau$ and a frame $g\in SL_3$. Set $Ds=-\tau$, $D\tau=0$, $Dg=dg$, $DY=0$ on the Taylor coefficients and $Dx=-x\cdot\partial x$. Substitute
$$
 \begin{aligned}
 X(y,p,q)&=\big((dg)g^{-1}y+g\tau,\ x(p,q)\big),\\
 F(y,p,q)&=(g^{-1})^*\big(\iota_{Y(y+s)}\nu_3\big).
 \end{aligned}                                                    \tag{1}
$$
In the second line the pullback acts on the spatial $y$ variables. This is a chain map for the [absolute differential](puncture.md#a-global-moving-frame-calculation). The square of a normal two-form vanishes, $Ds$ supplies its transport, and the frame terms are obtained by the product rule. Since $v=gY(s)$, support in $v$ becomes support in $s$ after formal expansion at $s=0$. The de Rham complex in $s$ with this support has only the residue
$$
              \frac{\tau^1\tau^2\tau^3}{s^1s^2s^3}
$$
in degree six, including the three localization shifts. This follows by differentiation of negative Laurent powers in each coordinate. In the residue the frame and planar cohomologies are ordinary de Rham cohomology of $SL_3$ and absolute cohomology of $\mathfrak{ham}_2$. Denote the resulting cohomology-valued function by $P(Y)$. Its coefficients are regular in the entries of $M$ with $\det M$ inverted. Each fixed term uses only finite Taylor order, since the source is a finite Laurent expression and the change of parameters has invertible linear part. The same comparison applies to infinitesimal substitutions by the quotient rule. In particular the variation of the *entire* Laurent expression, including the normal equations of support, computes the derivative of $P$.

Use the normal weights two and planar weights three, with half-volume correction on forms as in [the linear calculation](planar-low.md#a-supported-test-with-the-full-planar-algebra). They give weight $6T$, since the ambient class is invariant under the determinant-one block torus by Cartan insertion of the linear ghost. One can take its character at every step, since the support coordinates are eigenvectors for this torus. Put $3R$ equal to the total of $j-1$ on the higher normal coefficients of orders $j\ge2$. For frame degree $a\in\{0,3,5,8\}$ the resulting planar group and degree are
$$
 H^n(\mathfrak{ham}_2)_{2(T-R)},\qquad n=6+2R-a .                  \tag{2}
$$
Indeed the total planar weight in the convention of (2) must satisfy $3\cdot 2(T-R)+2\cdot 3R=6T$, forcing $R$ integral. Principal weight minus ordinary degree gives $-6$ on the residue, $-a$ on the frame, $6R$ on normal terms and $4(T-R)-n$ on the planar ones. The required excess is $4T-12$. Equivalently every order of $Y$ has ordinary degree one, and the degree in $M$ at higher normal length $m$ is
$$
              (T+12)-6-n-a-m=T-2R-m .
$$
The degree $R=0$ gives zero by the [low planar theorem](planar-low.md), taking the planar linear algebra first. In that filtration only relative degrees $n,n-3$ can occur.

## The normal Euler variation and the translation area

Assume $P\ne0$. Fix a frame degree and the smallest $R$ with a nonzero term there. At that $R$ take the first nonzero Taylor degree $m$ in $Y-My$. The corresponding tensor is tested by polarization, on $m$ labelled inputs.

First, $P(Y)$ is invariant under volume-preserving normal changes fixing zero. Indeed insert a normal divergence-free $V(y+s)$ into $X$ in (1), with zero insertion into $F$. For the odd insertion $I$ along this substitution, the chain homotopy $DI+IQ$ is exactly the variation $Y\mapsto-[V,Y]$. Here $Q$ is the ambient differential and the spatial fields in an insertion are transported by $g$. The derivatives of $g$ and $s$ cancel the frame and translation terms. This calculation holds also on the localization complex with its total signs. Consequently, the leading tensor kills $[V,My]$ in any slot by differentiating invariance $m-1$ times with nonlinear $V$.

Take $M$ diagonal with generic eigenvalues $\lambda_i$ summing to zero. On monomials the commutator with $My$ is diagonal. The only surviving higher normal directions are
$$
           t^r C y,\qquad t=y^1y^2y^3,\qquad
           C\ \text{diagonal traceless},\quad r\ge1 .
$$
Indeed a monomial in component $i$ commutes precisely when its exponent vector minus $e_i$ pairs to zero with the eigenvalues. For generic eigenvalues this vector is a multiple of $(1,1,1)$, and divergence then gives the trace condition. Here $e_i$ is the coordinate vector. The fixed projection to these monomials continues to factor the leading tensor at special invertible diagonal matrices by regularity. In a nonzero test with indices $r_1,\ldots,r_m$ their sum equals $R$.

We now show that the direction $C=M$ also gives zero in each slot. This uses an insertion that does not lie in the normal divergence-free algebra. Fix the slot of index $r$ and put
$$
 h=t^r,\qquad V_N=\frac{h}{3r+3}E_y,\qquad
 V=V_N-\frac h2 E_{p,q},
$$
where $E$ denotes the Euler field in the indicated variables. Thus $\operatorname{div}_y V_N=h$ and $\operatorname{div}V=0$. Take the other inputs in diagonal form, so that $Y^i=y^i(\lambda_i+\sum_j c^i_j t^j)$ along this family. The normal spatial one-form
$$
       \gamma=\frac{t^r\,dy^1}{y^1(\lambda_1+\sum_j c^1_j t^j)}
$$
is regular in $y$ and satisfies $\gamma(Y)=h$. Use the planar Hamiltonian $H$ with $\iota_x(dp\wedge dq)=d_{\rm sp}H$, $H(0)=0$. Here $d_{\rm sp}$ is the spatial derivative with cochain coefficients kept first. Set $K=H-E_{p,q}H/2$ and $\omega=(xH)(0)/2$. Then
$$
 DH=-xH/2+\omega,\qquad DK+xK=\omega .
$$
The first equation follows from $Dx=-x\cdot\partial x$ and the normalization at zero. For the second use that $1-E_{p,q}/2$ acts as a derivation of the Hamiltonian bracket. The constant term $\omega$ is the closed planar translation area.

In the shifted normal coordinates in (1) insert
$$
                     IX=V,\qquad IF=d_{\rm sp}(K\gamma).
$$
Use the same frame transport as before. Write $A=\iota_Y\nu_3$ in these coordinates and denote by $x_K$ the Hamiltonian field of $K$. The vector component of $DI+IQ$ is zero, since
$$
       [V,x]=h x_K,\qquad
       (A\wedge d_{\rm sp}(K\gamma))^\sharp=h x_K .
$$
For the second identity the cross term is $-h\,\nu_3\wedge d_{\rm sp}K$ in volume $\nu_3\wedge dp\wedge dq$. The form component is
$$
 -\mathcal L_V A+d_{\rm sp}((DK+xK)\gamma)
       =-\iota_{[V_N,Y]+hY}\nu_3+\omega\,d_{\rm sp}\gamma .
$$
Thus with $\iota_W\nu_3=d_{\rm sp}\gamma$ and $\partial_Z$ denoting variation in direction $Z$, the identity in cohomology is
$$
              \partial_{[V_N,Y]+hY}P=\omega\,\partial_W P.          \tag{3}
$$
Here a coefficient of the right side uses the lower planar degree before multiplying by $\omega$.

Take the coefficient of the other $m-1$ labelled inputs. In $W$ each term using indices of sum $L$ has order $3(r+L)-2$. The entire term on the right therefore has normal index $R-1$ before multiplication by $\omega$. It vanishes by minimality of $R$. On the left $[V_N,My]=0$. The terms involving $Y-My$ in the direction of differentiation have Taylor length smaller than $m$ at the same $R$, hence vanish. This leaves precisely the desired zero direction $t^r My$.

## A single determinant pole

Use the following traceless companion and nonlinear tests:
$$
 M=\begin{pmatrix}0&-1&0\\0&0&1\\ c&b&0\end{pmatrix},
 \qquad
 Y=My+\sum_{\substack{1\le i\le m\\\mathrm{labelled\ slots}}}
                   \xi_i(y^2)^{3r_i+1} e_3 .
 \tag{4}
$$
The coefficient of $\xi_1\cdots\xi_m$ detects the leading tensor at generic eigenvalues. To see this, diagonalize in a determinant-one eigenframe. The eigenvectors can be chosen proportional to $(-1/\lambda_i,1,\lambda_i)$. In that frame projection of $(y^2)^{3r+1}e_3$ onto the diagonal mode is a nonzero common multiple of the diagonal projection of $y^2e_3$. Indeed the factor is the product of the three second entries of the eigenvectors to the power $r$, times $(3r+1)!/((r+1)!r!^2)$. The linear variation changes $b=\operatorname{tr}(M^2)/2$ by one at fixed $c=-\det M$. Thus its projected direction is independent of $M$, since the latter changes $c$ by $3c$. This and (3) prove detection.

The coefficient in (4) has at most a **simple** pole in $c$. One can see this before passing to planar or frame cohomology. Remove the factor $g$ from $v=gY(s)$ by the invertible linear change of the Laurent variables. This needs only regular functions of $g,g^{-1}$. To take the top translation residue change $s$ to $Y(s)$. Its Jacobian determinant is $-c$ even with all the $\xi_i$. The positive jets of $Y$ evaluated at $s$ involve only $s^2$ and the polynomial coefficients in (4). The other substituted jets are independent of $s$. Since $s^2=-Y^1(s)$, no entry of the inverse change involving $1/c$ is needed in the numerator. Only the inverse determinant remains. This argument uses the global polynomial coefficients obtained before restricting $M$.

Multiplying the tested coefficient by $c$ thus gives a nonzero polynomial in $b,c$. Its weighted degree is
$$
                  T-2R+3-2m,\qquad \deg b=2,\quad\deg c=3.
 \tag{5}
$$
Indeed scale $Y$ by $\lambda$ and then act by the normal coordinate substitution $\operatorname{diag}(\lambda,1,\lambda^{-1})$, with inverse on the output vector. This preserves companion form, scaling $b,c$ by $\lambda^2,\lambda^3$ and each $\xi_i$ by $\lambda^2$. The degree in all $Y$ coefficients is $T-2R$.

## Resonant spectra

Let $r$ be the largest of the $r_i$. For each $3\le N\le r+2$ and $1\le l<N$ with $\gcd(l,N)=1$, take
$$
 \lambda=(N-l,-N,l),\qquad
 \alpha=(-1,l-1,N-1),\qquad \beta=r(1,1,1)-\alpha .
$$
The eigenvalues are distinct and nonzero. Write $y^\alpha$ for the multi-index monomial. Both
$$
           V=y^\alpha y^1 e_1,\qquad
           W=y^\beta \operatorname{diag}(u)y
$$
are polynomial divergence-free nonlinear fields commuting with $My$, if $\sum_i u_i=1$, $(\beta+\mathbf1)\cdot u=0$, and $u=e_3$ when $\beta_3=-1$. For $\beta_3\ge0$ the two independent linear equations admit a solution. Their bracket is
$$
         [V,W]=(r+1)t^r\operatorname{diag}(u-e_1)y,\qquad
         \alpha\cdot(u-e_1)=r+2.
$$
Apply invariance under $V$ to the leading tensor with $W$ in the chosen slot. The actions on the other slots give zero since $W$ has zero diagonal projection. The displayed direction is therefore killed. It is independent of $M$ because $\alpha\cdot\lambda=0$. Together with (3) this kills the entire tested coefficient on every one of these spectra. All uses of (3) here are by specialization of an identity obtained at generic diagonal $M$.

Pull (5) back to the trace-zero plane in the eigenvalues via the elementary invariants $b,c$. It stays nonzero since every trace-zero spectrum occurs. For each $N$ there are $3\varphi(N)$ different zero lines in this plane, where $\varphi$ counts integers between one and $N$ coprime to $N$. Indeed choose the position of $-N$ in three ways, and the ordered positive entries are $N-l,l$. The triple is primitive and its orientation with two positive entries fixes the sign. Distinct $N$ give distinct lines. Every scalar component of the pulled-back polynomial is divisible by the product of their defining linear forms. We have proved the selection rule
$$
           \boxed{\quad T-2R+3-2m\ \ge\
                   3\sum_{\substack{3\le N\le r+2\\
                             \mathrm{primitive\ spectra}}}\varphi(N).\quad}
 \tag{6}
$$

At $T=11,13$, a slot of index $r\ge2$ would require the right side to be at least twelve, but the left side is at most ten. Thus $r=1$, $R=m$, and $T+3-4R\ge6$ leaves only $R=1,2$. The [relative planar ranks](../../further-twist/coherence/translations/area.md#other-weights-used-in-the-calculation) give zero in all degrees at weights $18,20,24$. At weight $22$ they leave only degree nine. This last case has $T=13,R=2$, so (2) requires relative degree $10-a$ or $7-a$ with $a=0,3,5,8$. Neither equals nine. This contradicts a first nonzero coefficient and proves the asserted restriction theorem.

Run `python3 -IB companion.py | cmp - companion.log` for the finite sign, resonance and degree checks. The substitution in (1) omits positive nonlinear normal vector ghosts. This calculation does not establish injectivity of restriction from the supported invertible stratum, nor does it exclude classes supported on exceptional spectra.
