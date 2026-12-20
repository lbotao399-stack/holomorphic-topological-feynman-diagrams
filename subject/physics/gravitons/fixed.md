# The extreme order at fixed rank

The [bound](README.md) is attained for **every** $m\ge2$ at fixed $SU(2)$, and in fact in any compact simple gauge algebra. Use total holomorphic derivatives of single-graviton components. They distinguish the odd outputs even at fixed colour dimension. At nonzero coupling the least number of input derivatives needed to reach $2m-3$ loops grows with exponent $3/2$. The statements concern the marked product on cochains.

## Ghost count and a lower bound on jets

Let $J$ count all input holomorphic derivatives including those in $dx$ slots. As in the [odd rank test](README.md), take a term of order $n>0$ with $s$ internal edges. The forest has $n-s$ components, each with one remaining interaction letter. If $q$ spokes hit spatial slots on $z$ distinct input traces, the delta factors have degree $4n+s+q$. Suppose $h$ of the $n-s$ surviving interaction letters are ghosts. Every other one supplies at least one additional odd coordinate from $C$. Integrating out the $n$ cubics leaves degree at least
$$
4n+s+q+n-s-h-3n=2n+q-h.
$$
In this count first pull all uncontracted original slots outside the odd integral. What remains depends on at most $2m+z$ independent odd variables of the inputs. Consequently
$$
h\ge 2n-2m+q-z\ge2n-2m.
$$
In particular there are at least $2m-6$ interaction ghosts at $n=2m-3$. At this order there are only singletons. The [singleton determinants](../chiral/products.md) differentiate every ghost at least once. This also follows by setting its momentum to zero in the current volume. The two derivatives per loop and translation of every input derivative give total derivative order $J+2n$.

Write $D=\dim\mathfrak g$ for the colour dimension. At positive derivative order $j$ only $D(j+1)$ independent odd ghost jets exist. Let $L$ be the largest nonnegative integer with $D L(L+3)/2\le\max(0,2m-6)$. Filling these shells in order shows that at saturation
$$
J+4m-6\ \ge\
\frac{D L(L+1)(L+2)}3
+(L+1)\left(\max(0,2m-6)-\frac{D L(L+3)}2\right).
$$
For example at $SU(2)$ and $m=25$, the first four shells use $42$ ghosts and $120$ derivatives. Two more ghosts cost ten, so $J\ge130-94=36$.

## Inputs and coefficient to be extracted

Use the [LLC](../../../sources/LLC_main.tex) superfield, metric $\delta_{AB}$, $[t_B,t_C]=iC^A{}_{BC}t_A$ and derivative components $\partial_{+\dot+},\partial_{+\dot-}$. Put $k=m-1$. The first two inputs are
$$
G_1=\operatorname{Tr}(\gamma^1)^{2k},\qquad
G_2=[\theta_3]\operatorname{Tr}
  \left(\frac{\partial_L C}{\partial\theta_2}\right)^{2k}
=-2k\operatorname{Tr}\big(\beta_1(\gamma^2)^{2k-1}\big).
$$
The first is the constant component for $\partial_L C/\partial\theta_1$. Begin with $G_2\star G_1$. Choose $k-1$ distinct pairs $(r,s)$ of nonnegative integers, ordered by increasing $(r+s,r)$. At each step take as **new left** factor
$$
\partial_{+\dot+}^{2r}\partial_{+\dot-}^{2s}
[\theta_1\theta_2]\operatorname{Tr}
  \left(\frac{\partial_L C}{\partial\theta_3}\right)^4.
$$
The trace can be in any fixed nontrivial finite-dimensional representation. The [only contact graph](sharp.md) joins the first two inputs and joins each new input to both of them. A pair of later inputs has equal polarization and cannot be linked. Every remaining interaction letter must be a ghost here, since the required external odd monomial has degree $1+2(k-1)=2k-1$ already used by the delta functions.

In the complexification take a long-root triple $X,Y,H$ with $[X,Y]=H$, $[H,X]=2X$, $[H,Y]=-2Y$. For $SU(2)$ these are $E_{12},E_{21},E_{11}-E_{22}$. Evaluate the scalar variables, using the supplied colour metric, at
$$
\gamma^1=X,\qquad \gamma^2=Y,\qquad
\partial_{+\dot-}\gamma^2=tY,\qquad
\partial_{+\dot-}\gamma^3=H .
$$
Here $t$ selects a single differentiated spectator. Give $\partial_{+\dot+}c$ the term $\zeta H$. For each chosen pair add the term
$$
\psi_{rs}X+\xi_{rs}Y
\quad\text{to}\quad
\partial_{+\dot+}^{r+1}\partial_{+\dot-}^{s}c .
$$
The parameters $\zeta,\psi_{rs},\xi_{rs}$ are independent odd coefficients. Set all remaining letters to zero. Extract the coefficient of
$$
t\zeta\prod_{\substack{(r,s)\\\mathrm{chosen\ pairs}}}\psi_{rs}\xi_{rs}.
$$
Only the initial triangle acts on a surviving $\gamma^2$. At every later step the old traces are on the right. Their spectators do not occur in the displacement exponential of LLC (eq-product2A). A first derivative on a future contracted slot would leave degree zero in $t$. Hence precisely one of the $k$ remaining $\gamma^2$ slots is differentiated. The spatial multiplier at the first step is $k/2$ including the triangle area. Each quartic leaves two spectators, each requiring one $+\dot-$ derivative.

## Exact moment of a differentiated quartic

For one new input let $p,q$ be the two ghost derivative waves and let the total spectator wave be $(0,w)$. Here $p_+,p_-$ denote the two components in the order $+\dot+,+\dot-$, likewise for $q$. Use the four fractions of the first integral in LLC (eq-product2A), lines 3117–3140. For compactness in the coefficient calculation put
$$
x=r_1 p_+,\quad y=r_3 q_+,\quad u=r_1 p_-,\quad v=r_3 q_- .
$$
The two displacements $z_{13},z_{23}$ and the surviving slots give total derivative wave
$$
\begin{aligned}
&r_1p-r_2\big(r_1p+r_3q+(0,w)\big)
 +r_3q-r_4\big(r_1p+r_3q+(0,w)\big)+(0,w)\\
&=(1-r_2-r_4)(x+y,u+v+w).
\end{aligned}
$$
The input rule $-2\partial_z$ cancels the $-1/2$ of the exponent. The product of current determinants is
$$
\frac{(xw+xv-uy)(yw-xv+uy)}{r_1r_3}.
$$

The two output root jets must have labels adding to $(2r,2s)$, since the determinants supply two plus derivatives and the spectators use two minus derivatives. The direct triangle selects $H$ by colour. Among the remaining labels the least one in the specified order is the average of two available labels only when both equal it. Induction forces one pair $\psi_{rs},\xi_{rs}$ at each step.

The coefficient of $x^{r+1}y^{r+1}u^sv^sw^2$ in
$$
(x+y)^{2r}(u+v+w)^{2s}
\big[xyw^2+(y-x)(xv-uy)w-(xv-uy)^2\big]
$$
divided by $\binom{2r}r\binom{2s}s$ is the sum of the respective three terms
$$
1+\frac{2s}{r+1}
+\left(s^2-\frac{rs(s-1)}{r+1}\right)
=\frac{(s+1)(r+s+1)}{r+1}.
$$
The remaining weight is $r_1^{r+s}r_3^{r+s}(1-r_2-r_4)^{2r+2s+1}$. Integrating $r_1,r_3$ from zero to one and $r_2,r_4$ on their triangle gives the single-pair moment
$$
\binom{2r}r\binom{2s}s
\frac{s+1}{(r+1)(r+s+1)(2r+2s+2)(2r+2s+3)} .
$$
The $w^2$ coefficient still has to be multiplied by two to hit the two spectators once each. For $(r,s)=(0,0),(0,1),(1,0),(1,1)$ the moments are $1/6,1/10,1/40,2/63$. Dropping ghost cross determinants would already fail at $(0,1)$.

## Long-root colour and phase

Write $(X,Y)=\delta_{AB}X^A Y^B$ for the fixed metric pairing. Invariance gives $(H,H)=2(X,Y)$. The $H$ eigenvalue of any root vector is at least $-2$, with equality only on the line of $Y$. Indeed the eigenvalue is twice the projection of that root onto the long root divided by its length, and no root is longer. The invariant tensor with $k$ entries $X$ and $k$ free slots thus only sees the $Y$ component of each free slot. For matrix arguments $U_j$ it is
$$
D^k\operatorname{Tr}(X^{2k})[U_1,\ldots,U_k]
=k!\operatorname{Tr}(H^{2k})
\prod_{j=1}^k\frac{(X,U_j)}{(X,Y)} .
$$
To fix the constant set every $U_j=Y$. In the root $\mathfrak{sl}_2$, $X+tY$ is conjugate to $\sqrt t H$ for $t\ne0$. Its even trace polynomial is $t^k\operatorname{Tr}(H^{2k})$. The same formula with $X,Y$ exchanged applies to the other trace. Its first matrix derivative is precisely the $\beta_1$ slot with the displayed minus sign in $G_2$. Both $\operatorname{Tr}(H^{2k})$ and $\operatorname{Tr}(H^4)$ are nonzero since the weights are real integers, some nonzero.

For the first triangle the $\beta_1$ derivative on the left gives $+\eta_1$ after the sign in $G_2$. The right scalar gives $-\eta_2\eta_3$. Moving the odd output past the integration triple gives another minus. The prefactor $i$ and output $ig$ give $-g$. The colour contraction in left-right order is
$$
\frac{(H,[Y,X])}{i(X,Y)^2}
=\frac{2i}{(X,Y)}.
$$
Only $\zeta$ survives here. At a later pair, with the $\gamma^1,\gamma^2$ order on the right, the [two odd integrations](../../verification/v12graviton/README.md) give
$$
\int d^3\eta\, d^3\xi\,
 (\eta_2\xi_1-\eta_1\xi_2)(-\eta_2\eta_3)(-\xi_3\xi_1)=1 .
$$
The reverse order gives the opposite sign and exchanges two odd ghosts. This removes the labelled $1/2!$. The two factors $1/i$ converting the structure constants to commutators cancel the sign of $(ig)^2$. In the resulting quartic Hessian, the two arguments are $[X,\psi_{rs}X+\xi_{rs}Y]/(X,Y)$ and $[Y,\psi_{rs}X+\xi_{rs}Y]/(X,Y)$. In this order the coefficient of $\psi_{rs}\xi_{rs}$ is
$$
\frac{D^2\operatorname{Tr}(H^4)[H,H]}{(X,Y)^2}
=\frac{12\operatorname{Tr}(H^4)}{(X,Y)^2}.
$$
All derivatives here are directional derivatives of the trace polynomial at the indicated matrix.

Combining the two base tensors, the triangle, the quartic Hessians and the moments gives the requested coefficient at $\hbar^{2m-3}$:
$$
\begin{aligned}
&-i\,\frac{k(k!)^2\operatorname{Tr}(H^{2k})^2}{(X,Y)}
\left(\frac{g}{32\pi^2}\right)^{2k-1}\\
&\quad\times\prod_{\substack{(r,s)\\\mathrm{chosen\ pairs}}}
\frac{24\operatorname{Tr}(H^4)}{(X,Y)^2}
\binom{2r}r\binom{2s}s
\frac{s+1}{(r+1)(r+s+1)(2r+2s+2)(2r+2s+3)} .
\end{aligned}
$$
For the fundamental of $SU(2)$ in LLC, $(X,Y)=2$ and $\operatorname{Tr}(H^{2k})=2$. At $m=2,3,4,5$ with the first available labels this gives, after extracting $-i(g/(32\pi^2))^{2m-3}$,
$$
 2,\qquad32,\qquad\frac{2592}{5},\qquad\frac{82944}{25}.
$$

## Cost of saturation

Take the first $m-2$ pairs. Let $d$ be the largest integer with $d(d+1)/2\le m-2$. Filling shells $r+s=0,\ldots,d-1$ and part of the next one costs
$$
J=\frac{2(d-1)d(d+1)}3+2d\left(m-2-\frac{d(d+1)}2\right).
$$
Denoting the minimum over all such single-trace inputs and bracketings by $J_{\min}(m)$, the two shell bounds give
$$
\frac{8}{3\sqrt D}
\le\liminf_{m\to\infty}\frac{J_{\min}(m)}{m^{3/2}}
\le\limsup_{m\to\infty}\frac{J_{\min}(m)}{m^{3/2}}
\le\frac{4\sqrt2}{3}.
$$
Indeed $L/\sqrt m$ tends to $2/\sqrt D$ and $d/\sqrt m$ to $\sqrt2$, with both partially filled shells contributing at most a linear term. The upper construction permits arbitrarily long traces even at fixed rank. Their trace relations do not remove the nonzero cochain coefficient in this test.

[Replay](jets.py) · [results](jets.log). The displaced formula is expanded before integrating the four parameters. The checks include 20 failed controls omitting cross terms, six root representations, non-root directions at $SU(N)$ for $2\le N\le5$ and 210 matched labels per root.
