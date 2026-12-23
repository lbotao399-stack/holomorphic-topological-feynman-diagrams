# The punctured one-exterior class never extends

Let $T>0$ be odd. At total scaling $5T$ the [regular scalar complex](mixed-moment.md) $C$ has
$$
 \boxed{H^1(C;e)=0\quad\text{for every excess }e.}
$$
Here the cohomological index counts exterior coordinates, and the input differential has excess $e+1$. By the [regular to punctured injection](mixed-tower.md#exterior-degree-one-of-the-ordinary-scalar-complex) only $e=4T-3$ needs proof. The punctured cohomology there has dimension one. We detect its generator by a residue on polynomial potentials in the single spatial coordinate $y$.

## A representative from the full radial period

Keep $R=q+zy+P(q,y)$ and $a=h_{0,2}$ invertible. Write $q=Q(z,R,y)$ for the inverse in $q$. Use the full period
$$
 I(z,R)=\frac{2}{\pi}\int_{Y_-}^{Y_+} Q^{1/2}Q_R\,dy ,
$$
where $Y_\pm$ are the two nearby roots of $Q=0$. In particular at $P=a y^2$,
$$
 I=\frac{R+z^2/(4a)}{\sqrt a}.
$$
The definition is formal at $z=R=0$. One may take $a>0$ and real polynomial perturbations to check the coefficients. Indeed $Q$ has a nondegenerate critical point in $y$ near zero. Translate to that point and use the square root of the unit quadratic factor to write $Q=Q_{\rm crit}-v^2$. Integrating over $v$ between the two square roots of $Q_{\rm crit}$ leaves a power series in $Q_{\rm crit}$, since the odd terms vanish. Every coefficient uses only divisions by powers of $a$ and its square root, apart from numerical constants. The period changes sign with the branch of $\sqrt a$ and has invertible $R$ derivative.

For a bare field $U$ use its corrected Hamiltonian $H$ and variation $\delta_U$ in the [scalar lift](mixed-moment.md#a-scalar-lift). The combined field acts by
$$
 \widehat V_U=H_R\partial_z-H_z\partial_R-\delta_U
$$
in the plane and on parameters. It kills $I$. In fact the volume in $(z,R,y)$ has density $Q^{1/2}Q_R$ after the angular variables are integrated out. The spatial vector has zero divergence and the parameter part is independent of space. In the combined derivative of the density the planar divergence is zero. What remains is minus the $y$ derivative of the density times the $y$ component, with the derivative on their product. Its two endpoint fluxes vanish. The same endpoint vanishing removes the moving boundary terms in the derivative of $I$.

Invert $I$ for $R=R(z,I)$ and put
$$
 Z(z,I)=\int_0^z R_I(s,I)\,ds .
$$
Then $dZ\wedge dI=dz\wedge dR$ at fixed parameters. The combined field preserves this relative area form and fixes $I$, so $\widehat V_U Z$ is independent of $Z$. Evaluation at $z=0$ gives
$$
 L_U(I)=\widehat V_U Z=\partial_I H(0,R(0,I)).
$$
Thus $U\mapsto [I^T]L_U$ is a scalar one-cocycle. Indeed the combined fields close under the bracket of the scalar lift, and in the $Z$ component their bracket is just the parameter action on the two functions $L$. The parameter action is $-\delta_U$, exactly the one in the cochain differential. The branch sign disappears because $[I^T]L_U=(T+1)[I^{T+1}]H(0,R(0,I))$.

For clarity, under the two parameter scalings of the [grading table](mixed-support.md) let the spatial coordinates transform by the inverse weights. The $(S,e)$ weights on $z,R,I$ are then $(-1,-2),(-4,-4),(-5,-4)$. Hence for $U=z^pR^s$ the coefficient above has weights $(5T+5-p-4s,4T+4-2p-4s)$. Multiplying by its exterior coordinate gives $(5T,4T-3)$. Only finitely many letters and monomials enter, since $a$ is the only commuting letter of excess zero.

At $P=a y^2$ take $H=I^{T+1}/(T+1)$, with its powers of $z$ at least two as the bare field at that point. It stabilizes the potential. A divergence-free lift has $Vz=I^T/\sqrt a$, $Vy=-Vz/(2a)$ and $Vx^i=0$. Its evaluation on this cocycle is one, whereas the derivative of a scalar function of the parameters evaluates to zero on a stabilizer. This proves that the cocycle generates the punctured class.

## An exact test on a recentered potential

For a polynomial $P(y)$ start with the one-parameter family
$$
 P_t(y)=P(t+y)-P(t)-P'(t)y,\qquad a(t)=P''(t)/2 .
$$
On it the anchor of $U=z^2$ is $2\,d/dt$. Indeed $H=z^2+4a(t)R$, $Vz=4a(t)$ and $Vy=-2$ give $-\delta_U P_t=2P_t'(y)-4a(t)y$. The one-cocycle on this field is therefore
$$
 4N a(t)[I^N]R(0,I;t),\qquad N=T+1 .
$$
Here $N$ is even. A regular representative would give a polynomial in $t$. An exact Laurent correction gives a rational total derivative. Neither has a $t^{-1}$ coefficient in the Laurent expansion at zero. This is still true over the dual numbers used below, by expanding the rational functions in the infinitesimal parameter first.

Choose an integer $d\ge 3$, and set
$$
 P(y)=\frac{2y^d}{d(d-1)}+\epsilon y^E,\qquad
 E=\frac{N-2}{2}d+N+1,\qquad \epsilon^2=0 .
$$
In the recentered period set $y=tv$ and $R=t^d R_0$. The effective perturbation is $\epsilon t^{E-d}$, the period scales by $t^{(d+2)/2}$ and $a$ scales by $t^{d-2}$. Thus
$$
 [\epsilon]\,a(t)[I^N]R(0,I;t)
   =t^{-1} B_N(d),\qquad
 B_N(d)=[\epsilon]\,a(1)[I^N]R(0,I;1).
$$
Indeed $2d-2-N(d+2)/2+E-d=-1$. Since the unperturbed quadratic coefficient at $t=1$ is one, $B_N(d)$ is a polynomial in $d$. The higher coefficients of the unperturbed potential are $2\binom d j/(d(d-1))$ for $j\ge3$, and the perturbation uses $\binom E j$ for $j\ge2$. Only finitely many coefficients are used. We show $B_N'(2)<0$, which proves nonvanishing at some integer $d\ge3$ for every $N$.

## The derivative at the quadratic potential

At $z=0$ write the potential as $y^2+V(y)$ and define
$$
 \langle f\rangle_R
   =\frac1\pi\int_{-\sqrt R}^{\sqrt R}
      \frac{f(y)}{\sqrt{R-y^2}}\,dy,\qquad
 g_j=\frac{\binom{2j}{j}}{4^j}.
$$
The even moment is $\langle y^{2j}\rangle_R=g_j R^j$ and the odd moments vanish. At potential degree at most two, inversion gives
$$
 R(0,I)=I+\langle V\rangle_I
   +\frac12\partial_I\left(\langle V\rangle_I^2-\langle V^2\rangle_I\right)
 \pmod{V^3}.
$$
Indeed the first variation of the period is $-\langle V\rangle_R$ and the second is $\partial_R\langle V^2\rangle_R$. For the latter identity change variables to the signed square root of the potential near zero before differentiating, or apply variation to the integral of $\sqrt{R-y^2-V(y)}$ with a fixed insertion and then differentiate in $R$.

At $t=1,d=2$ the variations in $d$ and $\epsilon$ are respectively
$$
 F=(1+y)^2\log(1+y)-y-\tfrac32y^2,\qquad
 G=(1+y)^{2N-1}-1-(2N-1)y .
$$
Write $f_j=[y^j]F=2(-1)^{j-3}/(j(j-1)(j-2))$ for $j\ge3$. The mixed derivative of the potential has $y^{2N}$ coefficient $(N-2)/(4N)$ by differentiation of $\binom E{2N}$. The variation of $a(1)$ in $\epsilon$ is $\binom{2N-1}2$, and $\binom{2N-1}2f_{2N}=-1/(2N)$. Consequently
$$
 B_N'(2)=
 g_N\frac{N-4}{4N}
 -(N+1)g_{N+1}[y^{2N+2}]FG
 +(N+1)[I^{N+1}]\langle F\rangle_I\langle G\rangle_I .
$$
The last term is nonpositive since the even coefficients of $F$ are nonpositive and those of $G$ are nonnegative. The remaining product has
$$
 [y^{2N+2}]FG
 =\frac1{2N+2}-f_{2N+2}-(2N-1)f_{2N+1}
 >\frac1{2N+2}-\frac{2}{(2N+1)2N}.
$$
Using $(N+1)g_{N+1}/g_N=(2N+1)/2$ gives
$$
 \frac{B_N'(2)}{g_N}<
 \frac{N-4}{4N}-\frac{2N+1}{4N+4}+\frac1{2N}
 =-\frac{N^2+2N+2}{4N(N+1)}<0 .
$$
This proves the nonzero residue test. No nonzero multiple of the punctured cocycle can have a regular representative.

In particular at exterior count two and $h=0$ the kernel in the [absolute scalar test](mixed-poles.md) has dimension exactly $\dim H^1(C[a^{-1}]/C;4T-3)-1$. For $h=12,16$ it has dimension $\dim H^1(C[a^{-1}]/C;4T-3+h)$, since no punctured one-exterior class has that excess.

[Replay](mixed-period.py) checks the derivative using direct reversion of the period series, independently of the second-variation formula.

For the replay, the signed square root of the recentered potential at $t=1$ gives
$$
 [R^{i+1}] I(0,R)=\frac{g_i}{i+1}
 [y^{2i}]\left(\frac{P_1(y)}{y^2}\right)^{-i-1/2}.
$$
Indeed Lagrange inversion gives the Jacobian of its inverse, and integration against the semicircle gives $g_i/(i+1)$. A second inversion yields $[I^N]R(0,I)=[R^{N-1}](I(0,R)/R)^{-N}/N$. The normalized coefficient of $y^j$ in $P_1(y)/y^2$ has $d$ degree at most $j$ at order zero and $j+2$ at order one in $\epsilon$. Thus $\deg_d B_N\le 2N$. The replay differentiates by exact interpolation at integer $d$.
