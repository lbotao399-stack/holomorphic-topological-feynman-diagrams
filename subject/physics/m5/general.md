# The adjoint three-sheet blocks for every neutral weight

Use the [two unit steps](fusion.md#a-segment-on-every-adjacent-pair) and the [charged nulls and global Ward reduction](channels.md#charged-null-relations). Take $M\ge4$ coprime to three and
$$
 p=-c',\qquad \kappa=p(d+p),\qquad t=\frac{p^2}{\kappa}=\frac3{M+3}.
$$
At zero put charge $p\mu$ with Dynkin labels $\mu=(a,b)$. At one put $p\theta$ with $\theta=\alpha_1+\alpha_2=\rho$. The neutral labels and their two [integer segment numbers](segments.md) are
$$
 a,b\ge0,\qquad a+b\le M,\qquad a-b\in3\mathbb Z,\qquad
 (r_1,r_2)=\left(\frac{2a+b}3,\frac{a+2b}3\right).
$$
The multiplicity of $\mu$ in $\theta\times\mu$ is the number of positive entries of $(a,b,M-a-b)$ minus one. Every other allowed output is an integrable root neighbor with multiplicity one. Indeed an ordered pair of distinct unit steps is fixed by the root difference. If the first step were forbidden it would decrease a zero affine label, and only its own inverse could restore that label.

## Ward bounds

Use $F,G,Z$ as in [the identical-input calculation](channels.md#how-many-data-determine-a-three-point-amplitude). The two nulls at one again leave at most $F,G$. With $G_0$ the $W_{-1}$ test at zero and $B$ the $W_{-2}$ test at one, the added cubic pole at zero gives
$$
 \begin{aligned}
 2G+B&=(w_\nu-w_\mu)F,\qquad G_0=-G-B,\qquad Z=3G+B,\\
 (3t-1)B&=2(h_\nu-h_\mu-h_\theta-1)G,\\
 2(h_\nu-h_\mu)G&=(3t-1)(w_\nu-w_\mu)F.
 \end{aligned}
$$
For $\nu=\mu+\gamma$ with $\gamma$ a root,
$$
 h_\nu-h_\mu=t(\langle\mu,\gamma\rangle+1)+(t-1)\langle\rho,\gamma\rangle .
$$
A zero would require $3$ to divide $M\langle\rho,\gamma\rangle$, impossible since the root heights are $\pm1,\pm2$. Thus one value suffices on these channels.

On the diagonal $G=G_0=Z$. For a top with current charges $(q_1,q_2,-q_1-q_2)$ the coefficients of $J_{1,-1},J_{2,-1}$ in $L_{-1},W_{-1}$ are
$$
 \begin{pmatrix}
 (2q_1+q_2)/\kappa & (q_1+2q_2)/\kappa\\
 q_2(-2q_1-q_2+3d/2) & (q_1+2q_2)(-q_1+d/2)
 \end{pmatrix}.
$$
Its determinant times $\kappa$ is $(q_1+2q_2)(q_2-q_1)(2q_1+q_2-d)$. On $a=0$ or $b=0$ with $\mu\ne0$ one of the first two factors vanishes for $p\mu$. On $a+b=M$ use the outgoing contragredient Fock charge $2d\rho-p\mu$. Its first coordinate minus its third is $4d-pM=d$, so the last factor vanishes. This is the reflected charge because the current zero modes transport across infinity as $2d\rho-J_0$ for the improved stress tensor. The $L_{-1}$ row is nonzero in each case. The corresponding $W_{-1}$ is a multiple of $L_{-1}$ on this top, and the same relation holds on its simple quotient. Translation therefore fixes $G_0$ or the transmitted $Z$ from $F$. This gives the required one-value bound on each open wall. The only neutral corner is $\mu=0$, with no diagonal channel.

These bounds equal the [simple fusion dimensions](fusion.md#identification-and-the-sheet-polynomial). As in the identical-input calculation, the injection of simple intertwiners into the Ward functionals with these nulls is surjective. It suffices to construct that many independent functionals. This proves descent through all three simple quotients.

## Diagonal chambers

Let $u,v$ be the positions of the $c'\alpha_1,c'\alpha_2$ screenings respectively. The transmitted charge is $p\mu$. Call $u<v$ order $12$ and $v<u$ order $21$ within the unit square. Use positive real loads and the same integration orientation in ordered positions. The density on either chamber is
$$
 f=u^A v^B(1-u)^C(1-v)^D |v-u|^E,\qquad
 (A,B,C,D,E)=(-ta,-tb,-t,-t,-t).
$$
Here $B$ now denotes the exponent. Use [compact integration chains](channels.md#the-integrals) for all descendants. In order $12$ the five face exponents modulo integers are
$$
 -ta,\quad -t,\quad -t,\quad -t(a+b+1),\quad -3t .
$$
Order $21$ replaces $a$ by $b$ on the first face. Thus either chamber is allowed when its smaller screening has positive Dynkin label. None of the indicated powers is then integral by coprimality and $a+b+1<M+3$. Integer shifts from all descendants preserve the loads. The compact-chain integrals equal the meromorphic continuations of the convergent moments, first by shrinking the collars where the real integrals converge and then by continuation of the transported branches. The screening residues vanish as in the identical-input calculation. The charged nulls used above already vanish at the indicated Fock insertions.

## The interior determinant

Suppose $a,b,M-a-b>0$. Write $[P]$ for the column of the two moments of $fP$, in order $12,21$. First take independent exponents and define
$$
 \Delta(E)=\det([1],[u]),\qquad
 U=2+A+C+E,\qquad V=2+B+D+E,\qquad R=2+A+B+E .
$$
Integrate the divergence of $f(u(1-u),v(1-v))$, first alone and then multiplied inside the divergence by $u$. Also integrate $\partial_u(fu(1-u)(u-v))$. The resulting identities are
$$
 \begin{aligned}
 U[u]+V[v]&=R[1],\\
 (U+1)[u^2]+V[uv]&=(R+1)[u],\\
 (U+1)[u^2]-(U-E)[uv]&=(2+A+E)[u]-(1+A)[v].
 \end{aligned}
$$
In particular $(U+V-E)[uv]=(1+B)[u]+(1+A)[v]$. Raising $E$ by one multiplies the two loads by $v-u$ and $u-v$ respectively. Substitution gives
$$
 \frac{\Delta(E+1)}{\Delta(E)}
 =\frac{(1+E)R(2+C+D+E)}{(U+1)V(U+V-E)} .
$$
To fix the normalization take nonnegative $A,B,C,D$ and positive $E$, replacing $E$ by $E+n$. In the first row substitute $u=s/n,1-v=r/n$. On the rescaled domain $(1-(s+r)/n)^{E+n}$ is bounded by $\exp(-s-r)$ and converges to it. The first row times $n^{A+D+2}$ therefore tends to $\Gamma(1+A)\Gamma(1+D)(1,0)$. The second row times $n^{B+C+2}$ tends to $\Gamma(1+B)\Gamma(1+C)(1,1)$. Using $\lim_{n\to\infty}n^{y-x}\Gamma(n+x)/\Gamma(n+y)=1$ in the finite recurrence and then continuing gives
$$
 \Delta(E)=
 \frac{\Gamma(1+A)\Gamma(1+B)\Gamma(1+C)\Gamma(1+D)
 \Gamma(1+E)\Gamma(R)\Gamma(2+C+D+E)}
 {\Gamma(U+1)\Gamma(V)\Gamma(U+V-E)} .
$$

Restore the physical exponents and set $q_1=p(2a+b)/3$, $q_2=p(b-a)/3$. In the transmitted top test the first two currents at infinity start with
$$
 J_1=q_1/z+c'(u-1)/z^2+\cdots,\qquad
 J_2=q_2/z+c'(v-u)/z^2+\cdots .
$$
The coefficient of $z^{-4}$ in the [Miura primary](spin3.md) gives the $Z$ integrand
$$
 \begin{aligned}
 P&=c'\big(D_1(u-1)+D_2(v-u)\big),\\
 D_1&=q_2(-2q_1-q_2+5d/2),\\
 D_2&=-q_1^2-2q_1q_2+7dq_1/2+3dq_2-3d^2 .
 \end{aligned}
$$
The first moment identity gives the determinant factor
$$
 c'\big(D_1-(U+V)D_2/V\big)=
 \frac{(c')^3}{t^2}U\big(3-t(a+b+3)\big).
$$
Consequently
$$
 \boxed{\displaystyle
 \det\begin{pmatrix}F_{12}&F_{21}\\ Z_{12}&Z_{21}\end{pmatrix}
 =
 \frac{(c')^3}{t^2}
 \frac{\Gamma(1-ta)\Gamma(1-tb)\Gamma(1-t)^3
 \Gamma(2-t(a+b+1))\Gamma(2-3t)}
 {\Gamma(2-t(a+2))\Gamma(2-t(b+2))\Gamma(3-t(a+b+3))}.}
$$
The first two denominator arguments are nonintegral since $a+2,b+2<M+3$. The last one is strictly positive by $a+b<M$. All numerator factors are finite and gamma has no zeros. Thus the two ordered blocks form a basis.

## The diagonal on the walls

Write $\mathrm B$ for Euler's beta function, continued as the gamma quotient. For $a=0<b<M$ take order $21$ only. Integrate $u$ from $v$ to one by $u=v+(1-v)x$. This gives
$$
 F_{21}=\mathrm B(1-t,1-t)\,\mathrm B(1-tb,2-3t).
$$
For $b=0<a<M$ exchange the labels and use $F_{12}$. The excluded chamber has a face with trivial monodromy. These formulas are nonzero since the last denominator is $\Gamma(3-t(b+3))$ or its exchanged value and $a,b<M$.

For $a+b=M$ both orders are available. The exponents obey $R+C+D+1=0$. In order $12$ use $u=xv$ and then $v=w/(1-x+xw)$. The $v$ part transforms by
$$
 v^{R-1}(1-v)^D(1-xv)^C\,dv
 =w^{R-1}(1-w)^D(1-x)^{1+C+D}
 (1-x+xw)^{-R-C-D-1}\,dw .
$$
The last factor is one. Multiplication by $x^A(1-x)^E$ and integration give
$$
 \begin{aligned}
 F_{12}&=\mathrm B(2t-1,1-t)\,\mathrm B(1-ta,2-3t),\\
 F_{21}&=\mathrm B(2t-1,1-t)\,\mathrm B(1-tb,2-3t).
 \end{aligned}
$$
The identity follows first in the convergent region on the balanced hyperplane, for instance $1/2<t<2/3$, $A=B=(3t-3)/2$, $C=D=E=-t$, and then by meromorphic continuation. Both periods are finite nonzero since $-1<2t-1<0$ and $a,b<M$. By the one-value Ward bound their ratio is the ratio of the complete blocks.

## Root steps

For the allowed step $\nu=\mu+\theta$, no screening is needed and $F=1$. For $\nu=\mu+\alpha_1$ a single $c'\alpha_2$ screening gives $F=\mathrm B(1-tb,1-t)$, with $a,b$ exchanged for $\nu=\mu+\alpha_2$. The screened label is positive and at most $M-1$, so these compact periods exist and are nonzero. For a negative step exchange zero and infinity on the corresponding trilinear block, starting with input $\nu^*$ and output $\mu^*$, where the star exchanges the two Dynkin labels. The reversed difference $\mu^*-\nu^*$ is positive and $\theta$ is self-dual. This obtains the remaining blocks by permutation of the insertions.

Run `python3 -IB general.py | cmp - general.log` for the exact moment identities, integer chamber tests and wall checks.

Independent calculation by Codex `bulk_four`.
