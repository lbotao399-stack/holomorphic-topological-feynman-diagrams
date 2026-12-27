# Two different cancellations in real four-wave kinematics

In the [scalar master equation](all-orders.md#the-scalar-equation), take the second Taylor coefficient in $V=(\operatorname{tr}M^3)^2$ at fixed $s=\lambda g$ and $d=-\operatorname{tr}M^2/2$. In the [rank-one five-dimensional family](triality.md) this selects $\sigma_3^4$ at fixed $\sigma_2$, up to the common factor from $\sigma_3^2=-1536s^3V$. The three terms are the binary Jacobiator, the two-loop integral with one quantum-corrected vertex, and the four-loop integral with classical Moyal vertices. Higher geometric loops do not enter. For real momenta the four-loop term has a fixed sign after removing the alternating factor. The other two terms each have a unique sign reversal in the angular variable specified below.

## A real configuration that isolates four loops

For $d=0$ take incoming momenta
$$
 p_0=(1,0),\qquad p_1=(0,1),\qquad
 p_2=(-1-Z,-Z),\qquad p_3=(Z,Z-1),\qquad Z>1 .
$$
They sum to zero. Write $x=[p_0,p_1]$, $y=[p_1,p_2]$, $z=[p_2,p_0]$, using the two-dimensional determinant. Here $(x,y,z)=(1,1+Z,Z)$. Take $Z^2$ to be the unique real root greater than one of
$$
 11615740901623(Z^8+1)
 -16173516742217(Z^6+Z^2)-6962190415355 Z^4=0 .
$$
Then
$$
    \frac{19357}{10000}< Z^2 <\frac{19358}{10000}.
$$
On this frame the **entire dressed two-loop term at $s^6V^2$ is zero**. The binary Jacobiator at that order equals the negative of the four-loop integral and is nonzero. The same test at another, transcendental, value
$$
    \frac{48843}{10000}<Z^2<\frac{48844}{10000}
$$
gives zero binary Jacobiator and two nonzero opposite loop contributions. At $d=0$ the five-dimensional coefficient is an analytic extraction at $\sigma_2=0$, where the only real triple of $\epsilon_i$ is zero. The normal background still permits variation of $V$ on real traceless matrices, for instance with the only nonzero entries in positions $(1,2),(2,3),(3,1)$ equal to $1,1,t$ respectively, giving $V=9t^2$. The first-order response in $V$ is excluded by the extraction. These tests concern the local four-wave Ward identity.

## All real shapes

Use the [alternating coordinates](projections.md#the-remaining-two-coordinates) on $(y,z,x,0)$. The three squares of differences of pair sums in one ordering are
$$
    u=(y+z-x)^2,\qquad v=(y+x-z)^2,\qquad w=(y-z-x)^2,\qquad P=u+v+w .
$$
In that ordering $\Delta=(u-v)(u-w)(v-w)/64$ is the Vandermonde on the four entries. Every nonnegative triple occurs. For chosen square roots $a,b,c$ in the same order take $(x,y,z)=((b-c)/2,(a+b)/2,(a-c)/2)$. When $x\ne0$ use $p_0=(1,0)$, $p_1=(0,x)$ and $p_2=(-y/x,-z)$ and restore balance with $p_3$. Each contact contains $\Delta$. Its quotient is symmetric, so sort $u>v>w\ge0$ and keep the sign of the original $\Delta$. Equal entries give the automatic zeros. Define the ratios
$$
                    R=u/v>1,\qquad \rho=w/v\in[0,1).
$$
The previous frame has $R=Z^2,\rho=0$.

At $d=0$ the three contributions at $s^6V^2$ divided by $\Delta$ are homogeneous quartics in $u,v,w$. Denote their zeros in $R$ by $R_2(\rho)$ for two loops and $R_0(\rho)$ for the binary term. Both are simple and strictly increasing in $\rho$. The signs are
$$
\begin{array}{c|ccc}
 &1<R<R_2 & R_2<R<R_0 & R>R_0\\ \hline
 \text{binary Jacobiator}&+&+&-\\
 \text{two loops}&-&+&+\\
 \text{four loops}&-&-&-
\end{array}
$$
In particular for **every** $\rho$ the interval $17/4\le R\le39/8$ lies between the two zeros. For algebraic $\rho$ the first zero is algebraic and the second is transcendental.

## Exact sign calculation

Use $J_{m,n}$ for the [two Jacobi monomials](projections.md#eliminating-the-unknown-action-coefficients) and $j_{7,7}=J_{7,7}/2$. Let $b_3=-323/675675$ be the coefficient of $V$ in $c_3$, and $u_6=[V^2]c_6$ the [integrated bulk coefficient](soft_distinct.md). The quartics for the tree and four loops are
$$
 \frac{u_6 J_{1,13}+b_3^2 j_{7,7}}{\Delta},
 \qquad
 \frac{K_6}{\Delta}.
$$
Their negative sum gives the dressed two-loop term. The $u_6$ cancels from it by [the first equation of (4)](projections.md#eliminating-the-unknown-action-coefficients). Thus the first quartic in the example is obtained from two-loop data alone. One can check the part quadratic in the lower-order vertex directly,
$$
 \frac{j_{7,7}}{\Delta}=-\frac{7}{256}Q^2,\qquad
 Q=u^2+v^2+w^2-uv-vw-wu.
$$

Expand in $u-v,v-w,w$ after any indicated differentiation. Each entry lists signs at a fixed power of $u-v$, in decreasing powers of $v-w$. The [exact replay](real_channels.py) obtains
$$
\begin{array}{c|ccccc}
 \text{power of }u-v &4&3&2&1&0\\\hline
 \text{four loops}&-&--&---&----&-----\\
 \text{two loops}&+&++&+--&----&-----\\
 \text{tree}&-&++&+++&++++&+++++\\
 J_{1,13}/\Delta&+&++&+++&++++&+++++\\
 \partial_w(\text{two loops})&&-&--&---&----\\
 \partial_w(\text{tree})&&+&++&+++&++++
\end{array}
$$
The signs involving $\pi^2$ use the alternating bounds from $16\arctan(1/5)-4\arctan(1/239)$ with $(32,13)$ and $(33,12)$ terms.

At $v=1,w=\rho$ the polynomial in $u-v$ has one sign change for two loops regardless of the quadratic coefficient. The tree also has one. Descartes' rule and the opposite endpoint signs give exactly one simple root each. At the first root the tree is positive because the four-loop term is strictly negative. At the second the two-loop term is positive. The two derivative rows give strict monotonicity by implicit differentiation. At $\rho=1$ use the extended quotients, for which
$$
 42166<10^4 R_2(1)<42167,\qquad
 101498<10^4 R_0(1)<101499.
$$
These bounds and those at $\rho=0$ give the common interval. For algebraic $\rho,R$ the tree cannot vanish because $J_{1,13}/\Delta>0$ and $u_6$ is a rational number plus a nonzero rational multiple of $\pi^2$.

## Turning on the Moyal deformation

The [convergence theorem](convergence.md) keeps these signs and the two simple zero curves for sufficiently small real $sdP$, with the zeros moving analytically. Indeed divide the coefficient of $V^2$ in each channel by $s^6\Delta P^4$, by analytic extension at $s=0$ or $\Delta=0$, on the compact triangle $u\ge v\ge w\ge0$ of normalized squares with sum one. The argument for divisibility is termwise alternation on the four entries. Analytic division by each distinct difference holds also at intersections, and the symmetric quotients are even in each unsquared coordinate. The terms of order $s^{6+j}d^j V^2$ then give the Taylor series in $sdP$. On the closed shape rectangle $(1/R,\rho)\in[0,1]^2$ the normalized triple is $(R,1,\rho)/(R+1+\rho)$ with its continuous extension at $1/R=0$. All signs away from neighborhoods of the two zero curves are uniform, including at that boundary. The implicit function theorem on the compact curves gives the assertion, including monotonicity and the common interval by strictness.

In particular the two-loop zero moves towards larger $R$. Write $R_2(\rho,sdP)$ for the continued root. At fixed shape parameter $\rho$,
$$
 \boxed{\displaystyle
 \frac1{500}< \left.\frac{\partial R_2}{\partial(sdP)}\right|_{sdP=0}
                      <\frac3{500}.}
$$
For the calculation take $T_6,T_7$ to be the two-loop coefficients at $s^6V^2,s^7dV^2$ after division by $\Delta$, evaluated at $(R,1,\rho)$. The [two projected equations](projections.md#eliminating-the-unknown-action-coefficients) give both over the rationals, since the higher binary coefficients cancel. The derivative is
$$
 -\frac{T_7}{(R+1+\rho)\partial_R T_6}
 \quad\text{at }R=R_2(\rho).
$$
For $k=1/500,3/500$ eliminate $R$ between $T_6$ and $T_7+k(R+1+\rho)\partial_R T_6$. Each resultant has degree twenty and no root on $[0,1]$ by exact real-root counting. At $\rho=0$ the second expression has signs $-,+$ respectively throughout the isolating interval above. This proves the bounds. With $\sigma_2=24sd$ the same signs apply at small positive $\sigma_2 P$ in the normalized five-dimensional cubic. The [large-area calculation](four-wave-probe.md#a-change-of-sign-with-momentum-scale) gives a finite positive scale at which each of two second-order responses changes sign.

~~~sh
python3 -IB real_channels.py | cmp - real_channels.log
~~~
