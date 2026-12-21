# Three probes and one internal cycle at fourth order

At $[p,q]=1$, $\sigma_2=0$, the six [ordered graphs](interval_four.md#absolute-convergence-and-census) with $h=3,L=3$ shift the coefficient of $s^6V^2$ by
$$
 -\frac{28887291750362158020049856379937}{1053268567158740752078008750000}
 +\frac{33048431314810078768349909}{11892766479469290455040000}\,\pi^2.
$$
The [individual entries](interval_collision.log) are in $\eta^4$ units. The factor between the two is $1536^2$.

## The time collision

Use the [folded matrices](interval_four.md#folded-kernel-including-time-order) $C,C_0,M,U,S,B,g,K$. Write $V_0=C^{\mathsf T}M^{-1}B$ so the single real row uses $m=V_0 b/2$ for relative probe times $b$ of covariance $2g$. For each cyclic triple $(i,j,k)$ let $n^{\mathsf T}b$ be the time of probe $i$ minus the time of $j$. For probe currents $x,y,z$ in this cyclic order put $A=U[x,y]$, $B_1=U[y,z]$, $H=U[z,x]$. The jump from negative to positive difference in $W_{3,1}$ is
$$
 J=\frac{A^3}{4320 U^5}
 (A B_1+A H+6 B_1^2-14 B_1 H+6 H^2).
$$
Indeed when probe $k$ is earliest this is the [adjacent jump](interval_four.md#word-projections), and when latest it is the same by oddness under reversal. The first distributional derivative has no point term at the triple collision. Gaussian integration by parts therefore gives
$$
 \mathbb E[m W_{3,1}]=
 \sum_{\substack{(i,j,k)\ \mathrm{cyclic}}}
 \frac{V_0g n\,J}{\sqrt{4\pi n^{\mathsf T}g n}} .
$$

Write $M$ in the internal and two probe blocks. For $r=S V_0 g n$ and $R=S n^{\mathsf T}g n$ the Schur complement gives
$$
 r=C^{\mathsf T}\binom{-M_{0,\rm probe}n}{Sn},
 \qquad R=S n^{\mathsf T} M_{\rm probe,probe} n-(M_{0,\rm probe} n)^2
         =\partial_{t_k}U .
$$
Here $t_k$ is the pendant length of probe $k$. The last equality is expansion in its rank-one matrix contribution. For the folded orientation $\epsilon$ define the degree-nine numerator
$$
 Z=\frac{\epsilon}{t_0 U^3}
 \det\binom{C_0\operatorname{diag}(r)}{UK}_{\widehat 0}.
$$
Each six-column planar minor has three horizontal brackets divisible by $U$. The pivot division follows from the radial relation. Both divisions are checked exactly. With $A_v$ the five vertex areas, the contribution per tie in the eight original lengths is
$$
 \frac{1}{4\pi\,4320\,|\operatorname{Aut}|}
 \int\frac{\Omega_8\,Z\,\prod_v(U A_v)\,
 A^3(A B_1+A H+6 B_1^2-14 B_1H+6 H^2)}
 {S U^{15}\sqrt R} .                                             \tag{1}
$$
The signed numerator has degree 39. The [replay](interval_collision.py) tests both orders of the third probe, the real row, the determinant and the areas on each tie at two nonzero points.

## Reduction to a tetrahedron

Suppress the two bivalent ghost sites. The corners are the ring sites of probes $k,i,j$ and the folded root. In that order except for placing the root second, number them $0,1,2,3$. Use total lengths $T$ in the edge order $01,02,03,12,13,23$. Thus $S=T_{02}+T_{03}+T_{23}$ and $R=\partial_{T_{01}} U$. For a monomial of powers $p_s$ on the eight segments let $m_u=\sum_{\substack{s\\\text{segments on }u}}(p_s+1)$ for each of the six chains. Integrating the splits leaves
$$
 \frac{\prod_s p_s!}{\prod_u\Gamma(m_u)}\prod_u T_u^{m_u-1}.
$$
Set $q=31/2$. Insert a further segment $w$ on edge $01$, using
$$
 \frac{1}{U^{15}\sqrt R}
 =\frac{\Gamma(q)}{\Gamma(15)\Gamma(1/2)}
 \int_0^\infty \frac{w^{-1/2}\,dw}{(U+w R)^q}.
$$
Combining it with $T_{01}$ changes the indices to
$$
 \alpha=(f,a,b,c,h,e)=(m_{01}+1/2,m_{02},m_{03},m_{12},m_{13},m_{23}).
$$
In this scalar calculation $h$ denotes the power on edge $13$. The resulting projective period and multiplier are
$$
 I(\alpha)=\int\frac{\Omega_6\prod_u T_u^{\alpha_u-1}}{S U^q},
 \qquad
 \frac{\Gamma(q)\prod_s p_s!}{14!\prod_u\Gamma(\alpha_u)}.
$$
One has $\sum_{\substack{u\\\text{six chains}}}\alpha_u=3q+1$. The [replay](interval_collision.py) checks the strict convergence conditions on every nonzero collected term,
$$
 \begin{gathered}
 0<a,b,e<q+1,\quad 0<c,h,f<q,\\
 f+a+c,\ f+b+h,\ c+h+e>q,\qquad a+b+e>q+1.
 \end{gathered}
$$
Indeed each proper subset of short lengths needs index sum above $q$ times its circuit count plus one if it contains the ring. The triangles and the five-edge subsets give precisely these tests.

## The mixed-dimension cut

Cut edge $01$ as in the [tetrahedron recursion](../../../../five-d-cs-costello/order-six/k4/period.md). Write $d=2q$ and use a regulator $D=d+z$, $Q=D/2$. Take $p^2=1$, and embed $p,l$ in the common $D$ directions of $k$. The extra two directions occur only in $k^2,(p-k)^2,(k-l)^2$, giving exactly $1/S$ upon Gaussian integration. Thus
$$
 \begin{aligned}
 K(a,b,c,h,e)&=
 \int\frac{d^{D+2}k\,d^D l}{\pi^{D+1}}
 \frac{1}{(k^2)^a((p-k)^2)^b(l^2)^c((p-l)^2)^h((k-l)^2)^e},\\
 I(\alpha)&=\frac{\prod_u\Gamma(\alpha_u)}{\Gamma(q)}
             K(a,b,c,h,e)\big|_{z=0}.
 \end{aligned}
$$
The ordinary Schwinger scale integral of the cut has power $n=a+b+c+h+e-d-1=q-f$. Its gamma factor cancels against the $T_{01}$ beta integral. In (1) the full monomial multiplier of $K$ is consequently $\prod_s p_s!/(4\pi\,4320\,14!\,|\operatorname{Aut}|)$.

Use the standard meromorphic continuation of the [cut recursion](../../../../five-d-cs-costello/order-six/k4/period.md#recursion-and-the-two-terminal-products). The extra $S$ is also a monomial times a positive analytic unit in each ordered Schwinger sector. The integration by parts formulas follow before the Schwinger integrals by Gaussian differentiation and continue in the indices. With shifted arguments denoted by their changes, the divergence along $k-l$ in the higher-dimensional integral gives
$$
 (D+2-a-b-2e)K
 =a\{K(a+1,e-1)-K(a+1,c-1)\}
 +b\{K(b+1,e-1)-K(b+1,h-1)\}.
$$
This lowers $c+h+e$. If $h=0$ interchange $(a,c)$ with $(b,h)$. At $c=0$ the divergence along $l-p$ in the lower-dimensional integral gives
$$
 (D-2h-e)K=e\{K(h-1,e+1)-K(b-1,e+1)\}.
$$
Indeed $2(l-p)\cdot(l-k)=(l-p)^2+(l-k)^2-(p-k)^2$, including the extra directions. This lowers $b+h$.

Write $G_D$ for the [unit-momentum bubble](../../../../five-d-cs-costello/order-six/k4/period.md). The three terminal values are
$$
 \begin{array}{c|l}
 e=0 & G_{D+2}(a,b)G_D(c,h)\\
 c=b=0 & G_{D+2}(a,e)G_D(h,a+e-Q-1)\\
 c=h=0 &
 \displaystyle\frac{\Gamma(e-Q)\Gamma(1+Q-e)}{\Gamma(e)}
 G_{2D+2-2e}(a,b).
 \end{array}
$$
Scaleless factors give zero. For the last row write $k_\perp$ for the extra two components. Integration in $l$ gives $\Gamma(e-Q)(k_\perp^2)^{Q-e}/\Gamma(e)$. The transverse Gaussian with this power gives $\Gamma(1+Q-e)$ and adds $2(1+Q-e)$ dimensions to the common $D$.

## Finite part

Put $X=G_D(1,1)$, $X_+=G_{D+2}(1,1)$ and
$$
 Y=\frac{\Gamma(Q-1)\Gamma(n-z)\Gamma(z)}
         {\Gamma(d+n-1-Q)\Gamma(3Q-d-n)} .
$$
The first two terminal rows are rational multiples of $X_+X$ and $X_+Y$, by the [bubble ratios](../../../../five-d-cs-costello/order-six/k4/period.md#recursion-and-the-two-terminal-products). For the last row use $(u)_j=\Gamma(u+j)/\Gamma(u)$. With $A=a-n$, $B=b-n$, reflection and gamma recurrence give its ratio to $X_+Y$ as
$$
 \frac{(-1)^{e-1}(z)_A(z)_B}{\Gamma(a)\Gamma(b)\Gamma(e)(2z)_{A+B}}
 \frac{\Gamma(D)\Gamma(z)\Gamma(d+n-1-Q)\Gamma(3Q-d-n)}
 {\Gamma(Q)\Gamma(Q-1)\Gamma(2z)} .
$$
Shifting the gamma functions to arguments starting at $1$ or $1/2$ leaves a rational factor times
$$
 H(z)=\frac{\Gamma(1+z)^2}{\Gamma(1+2z)}
 \frac{\Gamma(1/2-z/2)\Gamma(1/2+3z/2)}{\Gamma(1/2+z/2)^2}
 =1+\frac{\pi^2}{3}z^2\pmod{z^3},
$$
since the linear logarithmic terms cancel and the quadratic coefficient is $-\psi'(1)+\psi'(1/2)$.

The [recursion](interval_kite.py) stores the three rational coefficients of $zK$ in the basis $X_+X,X_+Y,X_+YH$. The last terminal has nonnegative order after multiplication by $z$, since $1+\mathbf1_{A>0}+\mathbf1_{B>0}-\mathbf1_{A+B>0}\ge0$. Before each division by a zero pivot the recursion requests one extra Taylor coefficient and checks that the numerator has zero constant term, separately in all three channels. At each convergent output it checks zero constant in the first and zero constant and linear terms in the sum of the other two. Hence the $z^2$ term of $H$ suffices. The result belongs to $\pi\mathbb Q+\pi^3\mathbb Q$.

Every one of the 48,147 mixed periods is included in a check using a convergent ordinary period. Lower one ring index by one, then sum the three mixed periods obtained by raising one of the three ring indices. This cancels $S$ identically. Both channels of the sum are compared to the [ordinary recursion](../../../../five-d-cs-costello/order-six/k4/period.py).

~~~sh
python3 -IB interval_collision.py | cmp - interval_collision.log
~~~
