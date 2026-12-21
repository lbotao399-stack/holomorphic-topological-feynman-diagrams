# The lightest nonconstant scalar on the magnetic product

For the [equal-radius family](ads.md) put $w=\min(m^2,n^2)/p^2$. The lightest nonconstant bosonic scalar in the two-derivative equations has squared mass times $L^2$ equal to the unique negative root of
$$
\begin{aligned}
 P(x,w)={}&x^5-52x^4+940x^3-6736x^2+13504x+17408\\
 &+w(15x^4-528x^3+5436x^2-14160x-11904)\\
 &+w^2(36x^3-792x^2+3744x-6912).
\end{aligned}                                                    \tag{1}
$$
It lies in $(-9/10,-3/4)$. Each of the two complementary pairs with the smaller absolute period carries the mode at angular degrees $(1,1)$, giving $2\cdot3\cdot3=18$ states. Combining with the [one-sphere spectrum](one_sphere.md) and [homogeneous masses](ads.md#leading-homogeneous-stability-test), the full spin-zero Breitenlohner–Freedman criterion is
$$
 \boxed{12\min(m^2,n^2)\ge p^2.}
$$
This tests the classical scalar sector. It does not include higher-derivative mass shifts.

## Coupled field equations

Set $L=1$ in the calculation. Write $\Box_3\phi=x\phi$ on $\mathrm{AdS}_3$. On the four spheres let $\lambda_i=\ell_i(\ell_i+1)$ and $\lambda=\sum_{\mathrm{spheres}\ i}\lambda_i$. For nonconstant harmonics $\lambda>0$. Write $d$ for the internal exterior derivative, $\delta=d^\dagger$ for its metric adjoint and $g$ for the internal metric. For $x<0$ take the metric and three-form variations
$$
 h_{\mu\nu}=-T g_{\mu\nu}\phi,\qquad h_{\mu a}=0,\qquad
 h_{ab}=H_{ab}\phi,\qquad T=g^{ab}H_{ab},\qquad
 \delta A_3=\phi\alpha+*_3d_3\phi\wedge\beta .
$$
Here $\alpha,\beta$ are internal forms of degrees three and one. Diffeomorphisms remove the external Hessian and mixed gradient. The trace-free external Ricci equation fixes the external coefficient to $-T$, since a nonconstant scalar with pure-trace Hessian would have $x=3$. Three-form gauge removes $d_3\phi$ wedged with an internal two-form and $\phi\,\mathrm{vol}_3$ times an internal function, using $d_3*_3d_3\phi=x\phi\,\mathrm{vol}_3$. This gauge covers every negative scalar mass. No zero-mode count is needed below.

Use the internal flux $F$ of [the magnetic solution](ads.md). For the divergence $D$ and the slot action $W$ put
$$
 (DH)_a=\nabla^b H_{ab},\qquad
 (WH)_{abcd}=4H_{[a}{}^eF_{|e|bcd]} .
$$
Let $(J\alpha)_a=\langle\iota_a F,\alpha\rangle$ and $Z\beta=*_8(F\wedge\beta)$, with pointwise form pairing. Contracting the area forms gives
$$
 JJ^\dagger=Z^\dagger Z=6I,\qquad JZ=0,\qquad
 \langle F,WH\rangle=6T,\qquad |F|^2=12.
$$
The first pair of norms counts incident and complementary flux squares. The cross term is the complementary product sum, zero by $F\wedge F=0$.

Write $\zeta=\alpha-Z\beta$, $K=WH+TF$ and $t=\langle F,d\alpha\rangle=\nabla^a(J\zeta)_a$. In the [source conventions (2.1)–(2.2)](https://arxiv.org/pdf/2612.29286v1#page=8), the linearized Hodge dual is
$$
 \delta(*_{11}F)=
 \phi\,\mathrm{vol}_3\wedge *_8(d\alpha-K)
 +*_3 d_3\phi\wedge *_8\alpha
 -d_3\phi\wedge *_8d\beta-x\phi *_8\beta .
$$
The total metric trace is $-2T\phi$, and $*_3^2=-1$. The two-, three- and one-external-leg parts of $d_{11}\delta(*_{11}F)+F\wedge\delta F=0$ give
$$
 \delta\zeta=0,\qquad x\zeta=\delta(d\alpha-K),\qquad
 x\beta=\delta d\beta+Z^\dagger\alpha .                           \tag{2}
$$
The zero-external-leg part follows by differentiation.

The mixed Ricci equation gives $DH+dT=J\zeta$. The internal Lichnerowicz eigenvalue is $\lambda$ in every tensor sector. In fact the rough Laplacian on a sphere decreases the scalar eigenvalue by one on one-forms and by four on trace-free symmetric two-tensors. In the latter case commute derivatives twice on the trace-free Hessian, using $R_{abcd}=g_{ac}g_{bd}-g_{ad}g_{bc}$, and rotate one slot for its partner. The Lichnerowicz curvature term restores four on that block and two on cross-sphere components. The internal Ricci variation divided by $\phi$ is then $(\lambda-x)H/2-D^\dagger J\zeta$, where $(D^\dagger v)_{ab}=-\nabla_{(a}v_{b)}$.

Varying the inverse metrics on the last three flux slots gives the tensor
$$
 H^{cd}\langle\iota_c\iota_aF,\iota_d\iota_bF\rangle
  =(W^\dagger WH)_{ab}-6H_{ab}.
$$
The subtracted term is the contribution of the first slot. The norm variation is $(2t-6T)\phi$. Thus the internal and traced equations are
$$
\begin{aligned}
 xH&=(\lambda-2)H+W^\dagger WH-2Tg
      -2D^\dagger J\zeta-2W^\dagger d\alpha+\tfrac23tg,\\
 xT&=(\lambda+6)T-\tfrac23t .
\end{aligned}                                                     \tag{3}
$$
The trace agrees with the external Einstein equation.

## Constraints and real spectrum

Let $E$ act on $(H,\zeta,\beta)$ by the three right sides of (3) and (2), using $\alpha=\zeta+Z\beta$. The constraints propagate as
$$
 (DH+dT-J\zeta)\circ E=(\lambda-2)(DH+dT-J\zeta),\qquad
 (\delta\zeta)\circ E=0 .                                        \tag{4}
$$
For the first identity, on any internal four-form $U$,
$$
 2(DW^\dagger U)_a
 =\nabla_a\langle F,U\rangle-\langle F,\iota_a dU\rangle-(J\delta U)_a,
 \qquad \operatorname{tr}W^\dagger U=4\langle F,U\rangle.
$$
The middle term is zero for $U=d\alpha$. For $U=WH$ it equals $6\nabla_a T+(J\delta WH)_a$ before its minus sign, since $\langle\iota_b F,\iota_a WH\rangle$ is symmetric in $a,b$ by the slot expansion. Use $J\delta(TF)=-6dT$ and $-2DD^\dagger v=-(\lambda-2)v+d(\nabla^a v_a)$ to obtain (4). The second identity is $\delta^2=0$. Hence every negative eigenvalue of the unrestricted matrix satisfies all constraints.

Let $P_j=\delta d/\lambda$ on internal $j$-forms in this harmonic sector. These are the orthogonal co-closed projections since $d\delta+\delta d=\lambda I$. Put
$$
 A=P_3\alpha,\quad B=P_1\beta,\qquad
 U=\lambda I+P_1Z^\dagger(1-P_3)ZP_1 .
$$
Since $Z$ sends exact one-forms to co-closed three-forms, (2) yields
$$
\begin{aligned}
 \alpha&=A+(1-P_3)ZB,& E_\beta&=UB+Z^\dagger A,\\
 E_B&=UB+P_1Z^\dagger A,& E_A&=\lambda A-\delta K+P_3Z E_\beta .
\end{aligned}                                                     \tag{5}
$$
On the constrained space use the quadratic form
$$
 \tfrac12(\|H\|^2+\|T\|^2)+\|A\|^2+\langle B,UB\rangle .
$$
Here the pairings are integrated over the spheres. Its kernel has $H=0,\ \beta$ exact and $\zeta=-Z\beta$, and is killed by $E$. On the quotient it is positive. For two constrained inputs indexed by $1,2$, the pairing of the first with $E$ applied to the second becomes
$$
\begin{aligned}
 &\tfrac{\lambda-2}2(\langle H_1,H_2\rangle+\langle T_1,T_2\rangle)
 +3\langle T_1,T_2\rangle+\tfrac12\langle WH_1,WH_2\rangle
 -\langle J\zeta_1,J\zeta_2\rangle\\
 &\quad-\langle K_1,dA_2\rangle-\langle dA_1,K_2\rangle
 +\lambda\langle A_1,A_2\rangle+\langle E_{\beta,1},E_{\beta,2}\rangle .
\end{aligned}
$$
In the divergence term use $DH_1=J\zeta_1-dT_1$ and integrate by parts. This proves symmetry. Together with (4) it proves reality of the full matrix spectrum, including the auxiliary roots $0,\lambda-2$.

## Uniform estimate for large angular momentum

For an eigenvalue $x<0$, (5) gives $\|B\|\le\sqrt6\|A\|/(\lambda-x)$ and
$$
 (\lambda-x)\|A\|^2\le\langle K,dA\rangle,\qquad
 \|J\zeta\|^2\le 6\left(1+\frac{36}{(\lambda-x)^2}\right)\|A\|^2 .
$$
Indeed $E_\beta=(1-P_1)Z^\dagger A-x(U-x)^{-1}P_1 Z^\dagger A$ on this eigenvector, so $\langle Z^\dagger A,E_\beta\rangle\ge0$. For the second inequality use $J\zeta=J\alpha$ and the orthogonal splitting in (5). Pairing (3) with $H,T$ gives
$$
\begin{aligned}
 \tfrac{\lambda-2-x}2(\|H\|^2+\|T\|^2)+3\|T\|^2+\tfrac12\|WH\|^2
 &=\langle K,dA\rangle+\|J\zeta\|^2\\
 &\le \left(1+\frac6\lambda+\frac{216}{\lambda^3}\right)\|K\|^2 ,
\end{aligned}
$$
using $\|dA\|^2=\lambda\|A\|^2$. By the four-slot Cauchy inequality $\|WH\|^2\le24\|H\|^2$, equivalently diagonalize $H$ and bound the squared sum of the four eigenvalues on each flux component. Also $\|K\|^2=\|WH\|^2+24\|T\|^2$. For $\lambda\ge50$ the factor is below $9/8$, so
$$
 \tfrac{\lambda-2-x}2(\|H\|^2+\|T\|^2)
 \le15\|H\|^2+24\|T\|^2 .
$$
This forces $H=A=B=0$ and excludes negative eigenvalues.

## Finite spectrum test

On sphere $i$ use an $L^2$ unit harmonic $Y_i$ and the four form states
$$
 Y_i,\quad dY_i,\quad *_2dY_i,\quad Y_i\sigma_i
$$
of squared norms $1,\lambda_i,\lambda_i,1$. Drop both one-forms at $\ell_i=0$. The differential sends the first state to the second and the third to $-\lambda_i$ times the fourth. Take the graded product of these spaces. The metric basis consists of four sphere traces, one-form products across different spheres with both index orders, and two trace-free symmetrized gradients on each sphere with $\ell_i\ge2$. The latter have divergence $(2-\lambda_i)/2$ times the generating one-form and squared norm $\lambda_i(\lambda_i-2)/2$. Their slot action on $F$ is zero. These bases are complete by the scalar and vector decomposition on each sphere, since a transverse trace-free tensor there would be a holomorphic quadratic differential or its conjugate and $S^2$ has none. In particular (2) keeps the three-form components with legs on three distinct spheres.

There are 743 ordered degree tuples with at least two nonzero degrees and $\lambda<50$. Interchanging the members of either pair $14,23$ exchanges $m,n$. Interchanging the pairs uses the [parity symmetry](ads.md#fixed-flux-and-the-two-central-charges). This leaves 131 representatives. Exclude the four tuples with a dipole on each member of a pair $12,34,13,24$, treated below. For all 130 other representatives the [replay](mixed.py) proves $x>-3/4$ as follows.

Write $a=m/p$, $b=n/p$ in the coefficient calculation. Each sign change preserves the spectrum. For example reversing spheres $1,2$ and sending $F$ to $-F$ flips just $a$. For $b$ reverse $1,3$ instead. In the scalar equations $F\mapsto-F$ is conjugated by $\zeta\mapsto-\zeta$. Assign degree one to the $H,\beta$ rows and columns of $E$ and degree zero to the $\zeta$ rows and columns. Every entry has degree at most the sum of its row and column degrees in $a,b$. If $D$ is the combined size of $H,\beta$, the characteristic coefficients on the circle are therefore polynomials in $a^2$ of degree at most $D$.

* At $(a,b)=(0,1)$ all coefficients of $\det(yI+4E+3I)$ are positive. Hence every root of $E$ is above $-3/4$ there.
* Put $q=3/4$. To evaluate $\det(E+qI)$, change columns from $\zeta$ to $\alpha=\zeta+Z\beta$ with unit determinant. The $\alpha$ block is $\delta d+qI$, with inverse $((\lambda+q)I-\delta d)/(q(\lambda+q))$. Its determinant is positive and flux independent. Take the Schur complement of this block and multiply the remaining matrix by $4^3 q(\lambda+q)$ to clear denominators. Call its determinant $R$.
* For $s=a^2/b^2$, $(1+s)^D R$ is a polynomial of degree at most $D\le44$. Interpolate at $D+1$ rational Pythagorean points. All coefficients, including the degree-$D$ term at $b=0$, are strictly positive. The [counts](mixed.log) are 8402 positive characteristic coefficients and 3958 positive determinant coefficients.

Reality and continuity now exclude any crossing of $-3/4$.

## The two dipoles

For degrees $(1,1,0,0)$ put $u=m^2/p^2$. The same degree argument at $D=12$ gives, by 13 exact characteristic polynomials,
$$
\begin{aligned}
 \det(xI-E)&=x^6(x-2)^4(x-8)Q(x,u)^2 R(x,u)P(x,u),\\
 Q(x,u)&=x^2+(3u-20)x+88-24u,\\
 R(x,u)&=x^4-(9u+28)x^3+(-36u^2+216u+252)x^2\\
 &\quad+(360u^2-1332u-784)x+864u^2+720u+640 .
\end{aligned}
$$
Here $P$ is (1). For $0\le u\le1$, the coefficients in $y$ of $Q(-y,u),R(-y,u),(\partial_x P)(-y,u)$ are positive, by substituting $u=s/(1+s)$ and clearing $(1+s)^2$. Also
$$
 P(0,u)=-128(3u+8)(18u-17).
$$
The negative root is unique whenever $u<17/18$. Write $P=A(x)u^2+B(x)u+C(x)$ in this paragraph. For $x<0$ it is concave in $u$. At $x=-9/10$ its discriminant $B^2-4AC$ is negative. At $x=-3/4$ the values at $u=0,1/2$ are $3151613/1024,1569995/1024$, both positive. Thus the root for $u=w$ lies in the claimed interval. Throughout that interval $A+B<0$ by evaluation at $-9/10$ and monotonicity. Hence
$$
 P(x,w)-P(x,1-w)=(2w-1)(A+B)>0
$$
for integer periods, since $w=1/2$ is impossible. The smaller-period pairs give the strictly lighter branch.

The sharp infimum on integer periods is the unique root in $(-9/10,-8/9)$ of
$$
 9x^8-576x^7+14088x^6-156768x^5+594064x^4+2862720x^3
 -29137664x^2+49975296x+69222400=0 .
$$
This is the primitive part of $B^2-4AC$. On that interval the maximizing fraction $-B/(2A)$ lies between $1/5$ and $1/3$, by the signs of $B+2A/5,B+2A/3$. The maximum increases strictly in $x$ and $P(-8/9,1/4)=2820448/59049>0$. The polynomial is irreducible modulo seven, so a rational minimizing fraction would contradict the quartic equation $2Aw+B=0$. Rational points on the unit circle are dense by the rational slope parametrization. Thus quantized periods approach this infimum even within the homogeneous stability range.

Run `python3 -IB mixed.py | cmp - mixed.log` with SymPy and python-flint.

## Comparing the two reductions at all angular degrees

For a single active sphere the [five-dimensional equations](one_sphere.md#exact-spectrum-test) use the transverse matrix $M$. The unrestricted eleven-dimensional matrix obeys
$$
 \frac{\det(xI-E)}{\det(xI-M)}
 =\begin{cases}
 x^5(x-8),& \ell=1,\\
 x^4(x-\lambda-6)(x-\lambda+2)^2,& \ell\ge 2.
 \end{cases}
$$
The longitudinal root is $\lambda+6$. No extra negative root occurs.

For $\ell\ge2$ the entries of the fourteen-dimensional $E$ are affine in $\lambda$. Indeed the one- and three-form metrics are both $\lambda I$, so $J,Z$ and their adjoints are constant. On three-forms $d$ is linear in $\lambda$ with constant adjoint. On one-forms the same observation holds. The adjoint divergence on the trace has one power of $\lambda$, while on trace-free gradients it is constant since their norm squared is $\lambda(\lambda-2)/2$. The latter do not enter $W$. Thus the determinant has degree at most fourteen. The right-hand product has degree at most ten by the displayed matrix in the five-dimensional calculation. The bound in $a^2$ above is eight for higher harmonics and six for the dipole. The [two-variable interpolation](match.py) uses all fifteen degrees $2$ through $16$ at nine distinct flux fractions and the dipole at seven. The [142 identities](match.log) therefore give polynomial equality on the whole family.

~~~sh
python3 -IB match.py | cmp - match.log
~~~
