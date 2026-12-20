# Loop bound and a rank-one witness for marked graviton products

Independent AI review using [LLC](../../../sources/LLC_main.tex), lines 142–151, 188–206, 293–301, 3016–3048, 3075–3170, 3581–3612, 4101–4128 and 4770–4803. The construction below uses the marked product on cochains with the printed order of insertions. No cohomological survival claim is needed.

## Upper bound

For $m\ge2$, take arbitrary holomorphic jets of components of the LLC single traces $\operatorname{Tr}(dC)^p$. In the notation of (b-00629),

$$
dC=dx^{+\dot a}\frac{\partial C}{\partial x^{+\dot a}}
   +d\theta_I\frac{\partial_L C}{\partial\theta_I},\qquad
\frac{\partial}{\partial x^{+\dot a}}=-\frac12\partial_{+\dot a}.
$$

Keep an independent odd triple at every original trace. Its $dx$ are odd, its $d\theta$ commute. Take coefficients after all contractions. This is allowed because the superfield functional derivative is even. In a fixed term, each contracted $dC$ slot carries either a holomorphic derivative or a left odd derivative along the **same commuting polarization** $d\theta$ for that trace. Extracting a mixed component sums over its slot placements. Giving the slots different polarizations would enlarge the hypotheses.

Expand any bracketing at total order $n>0$. By (eq-2-31), there are $n$ cubic interactions with independent odd triples and $2n$ physical edges. At any binary step the marked edge already occupies the insertion pair. A parallel physical edge is forbidden. Following uncontracted letters back through the earlier steps, each physical edge therefore joins an interaction to an original trace or to another interaction. This includes a contraction onto an earlier step's emitted field.

The propagator is $-\delta^{DE}\int d^3\eta\,(\delta/\delta C_v^D(\eta))(\delta/\delta C_w^E(\eta))$. With $\delta(\eta-\theta)=\prod_{I=1}^3(\eta_I-\theta_I)$ in increasing order, one has

$$
-\int d^3\eta\,\delta(\eta-\theta)\delta(\eta-\theta')
=-\delta(\theta-\theta').
$$

Thus each physical edge supplies three odd differences, reduced to two when its original endpoint uses an odd derivative. For that endpoint the resulting two-form annihilates translation along its commuting polarization. Holomorphic derivatives, including those of displaced contracted jets, never differentiate an odd coordinate.

Let $s$ count active original traces, $h$ edges between interactions, $q$ edges meeting a holomorphic slot of an original trace, and $z$ distinct traces touched by these $q$ edges. Then $z\le q$. Let $\ell$ count connected components after discarding the auxiliary edges and unused traces. The exterior degree required by the deltas alone is

$$
2(2n-h-q)+3(h+q)=4n+h+q.
$$

Each of the $s-z$ purely odd active traces loses one independent direction. There are three common translations per component, independent of these losses since every component has an interaction. Hence

$$
4n+h+q\le 3n+2s+z-3\ell,\qquad
n+h+q-z\le 2s-3\ell\le 2m-3.
$$

The direction count can be taken over the field of rational functions in the commuting polarizations. Polynomiality then gives the coefficient statement, also at special polarizations. This proves vanishing before integration and applies to the individual terms in every bracketing. Equality requires all traces active, one component and no interaction-to-interaction edge.

## Saturated inputs

Set $d=m-1$, $k=m-2$ and $n=2m-3$. Use the first, second, then $k$ copies of the third trace in a left-nested product. Here $\partial_{\theta_I}$ is the left derivative and the brackets extract the indicated ordered coefficient. The component expansion (A.13) gives

$$
\begin{aligned}
[\theta_3]\operatorname{Tr}(\partial_{\theta_1} C)^{2d}
 &=2d\,\operatorname{Tr}\!\left(\beta_2(\gamma^1)^{2d-1}\right),\\
[1]\operatorname{Tr}(\partial_{\theta_2} C)^{2d}
 &=\operatorname{Tr}(\gamma^2)^{2d},\\
[\theta_1\theta_2]\operatorname{Tr}(\partial_{\theta_3} C)^2
 &=2\operatorname{Tr}\!\left(\frac{\gamma^3 b}{ig}-\beta_1\beta_2\right).
\end{aligned}
$$

In particular the linear terms of $\partial_{\theta_3}C$ are $\theta_2\beta_1-\theta_1\beta_2$. Moving the odd fermions through the odd coordinates fixes the minus sign.

At equality each interaction in its binary step has exactly one spoke to each side, since there are $2n$ spokes and no internal edges. It links two original traces and emits one $C$. Before extracting the chosen external coefficients, the delta degree is $4n$. The $n$ integrations remove $3n$ degrees. The requested coefficients have total odd degree $1+2k=n$. Consequently the emitted fields and uncontracted $dC$ slots must all contribute their constant terms in the odd coordinates.

For polarizations along axes $I,J$, the contraction at a link is, in leaf order,

$$
\int d^3\eta\,
  \big(\partial_{\theta_I}\delta(\eta-\theta)\big)
  \big(\partial_{\theta'_J}\delta(\eta-\theta')\big)
 =\varepsilon^{IJK}(\theta'_K-\theta_K).
$$

Equal polarizations and repeated links vanish. The polarizations are $1,2,3,\ldots,3$. The only $2m-3$ allowed links are $12$ and $1j,2j$ for every $3\le j\le m$. Their product contains the required external monomial exactly once up to sign. Left nesting forces the first triangle and then $k$ two-loop fans. Each base trace is hit $d$ times, and each later trace twice. The surviving letters are $d$ copies each of $\gamma^1,\gamma^2$ and $n$ differentiated ghosts.

## Jet calculation

To project the output, send every $\partial_{+\dot-}^{\,a}\gamma^1$ for $a\ge0$ to the matrix unit $X=E_{12}$ and send $\gamma^2$ to $Y=E_{21}$. Keep only the ghost jet $\partial_{+\dot+}c$, denoted by $Z$. All other letters vanish in this test. Each emitted ghost already carries one derivative from the determinant of its triangle. Any additional derivative there is killed. Since $\epsilon^{\dot+\dot-}=1$, each determinant leaves the positive $\partial_{+\dot-}$ on the other factor.

Temporarily keep $x,y$ for the total minus momenta of the surviving first and second base letters after a given step. In the first triangle (eq-2-34) the derivative acts only on the first insertion before coincidence. The resulting momentum polynomial starts at $P_0(x,y)=x/2$, including the triangle area. In the first term of (eq-product2A), assign the first spoke of the old insertion to $\gamma^1$ and the second to $\gamma^2$. The two displaced coordinates are $z_{13},z_{23}$. An input derivative is evaluated by $-2\partial_z$ by (eq-sum-N4-letters). Its factor of $-2$ cancels the $-1/2$ in the exponential. The combinations $z_{14}-z_{13},z_{24}-z_{23}$ leave the two **negative** transfers $-r_2(x+y)$ and $-r_4(x+y)$.

The other two fractions integrate to one since their momenta hit already differentiated ghosts. The two determinant factors give $(x+y)^2$. The exchange of the spokes just exchanges $r_2,r_4$ in the integral. With $r=r_2$, $s=r_4$ the recurrence after $j$ such fans is

$$
P_{j+1}(x,y)=(x+y)^2
 \int_{\substack{r,s>0\\r+s<1}}dr\,ds\,(1-r-s)
 P_j\!\left(x-r(x+y),y-s(x+y)\right).
$$

Under the substitution the sum multiplies by $1-r-s$, while the difference changes by $(s-r)(x+y)$, whose integral against any symmetric weight vanishes. Since $\int (1-r-s)^a\,dr\,ds=1/((a+1)(a+2))$ on this simplex, induction gives

$$
\begin{aligned}
P_k(x,y)
 &=\frac{(x+y)^{2k}}4
   \left(\frac{x-y}{(2k+1)!}+\frac{2(x+y)}{(2k+2)!}\right),\\
P_k(d,0)&=\frac{m\,d^{2m-3}}{2(2m-2)!}.
\end{aligned}
$$

This keeps the momenta of contracted jets created by earlier steps. Setting the displacements to zero at every step would lose those terms.

## Ordered signs and colour

Use $[t_B,t_C]=iC^A{}_{BC}t_A$ and the fundamental trace $\operatorname{Tr}(t_A t_B)=\delta_{AB}/2$ as in LLC. In (A.16), a $\gamma^1$ contraction contributes $-\eta_2\eta_3$, a $\gamma^2$ contraction $-\eta_3\eta_1$, and a $\beta_I$ contraction $-\eta_I\partial_L/\partial\beta_I$. The superfield derivative is even. The first triangle therefore gives the sign

$$
\int d^3\eta\,Z(-\eta_2)(-\eta_3\eta_1)=-Z .
$$

The first contraction must hit $\beta_2$ on the first base. A scalar contraction there would give four odd variables in three coordinates. With the $i$ from (eq-2-34) and $ig$ from the emitted ghost the net scalar is $g/(32\pi^2)$, leaving the area in $P_0$.

In a later fan, the $\gamma^3 b$ term gives zero since the two old spokes require one odd coordinate each on the later insertion. Applying the two functional derivatives with colour labels $A,B$ and arguments $\eta,\xi$ to $-2\operatorname{Tr}(\beta_1\beta_2)$ gives

$$
2\operatorname{Tr}(t_A t_B)(\eta_2\xi_1-\eta_1\xi_2).
$$

In the ordered left integral $\int d^3\eta\,d^3\xi$ the $\xi$ integration acts first. For the $\gamma^1,\gamma^2$ assignment to the old spokes the coefficient is

$$
\int d^3\eta\,d^3\xi\;
  (-\eta_2\eta_3)(-\xi_3\xi_1)
  (\eta_2\xi_1-\eta_1\xi_2)=1 .
$$

Interchanging $\gamma^1,\gamma^2$ gives $-1$. Exchanging the two emitted odd ghosts restores the sign, so the assignments add and remove the $1/2!$ in (eq-product2A). The previously emitted ghosts commute with the even derivative operators and the new pair. The fan supplies $(ig)^2/(32\pi^2)^2$ times the two colour tensors with the mediator metric. Reversing the order of the two Berezin integrals alone changes this sign.

For $d$ arbitrary matrix directions $U_1,\ldots,U_d$, the remaining base tensor is

$$
\left.
\partial_{U_1}\cdots\partial_{U_d}\operatorname{Tr} M^{2d}
\right|_{M=X}
=2\,d!\prod_{j=1}^d\operatorname{Tr}(XU_j),
$$

where $\partial_U$ denotes differentiation of $M$ along $U$. Indeed $X^2=0$ forces alternation, there are two alternating patterns and $d!$ orders, and $XUX=\operatorname{Tr}(XU)X$. The $\beta_2$ derivative of the first input already gives the first matrix derivative in this formula. The same identity holds for $Y$. Thus the two base traces supply $4(d!)^2$ times the separate trace functionals on each link.

Put $H=[X,Y]=E_{11}-E_{22}$. Raising the trace functional $\operatorname{Tr}(X\,\cdot)$ with the metric $2\operatorname{Tr}$ gives $X/2$. The direct structure constant gives

$$
\frac{2}{i}\operatorname{Tr}(Z[X/2,Y/2])
=\frac{1}{2i}\operatorname{Tr}(HZ).
$$

In a fan the two structure constants supply $i^{-2}$, cancelling the sign of $(ig)^2$. Stripping the remaining $g^2$ and the displayed loop factors, the mediator contraction is

$$
\begin{aligned}
&2\operatorname{Tr}(Z[X/2,t_A])\,
  2\operatorname{Tr}(Z[Y/2,t^A])\\
&\qquad=\frac12\operatorname{Tr}([Z,X][Z,Y])
=\frac12\operatorname{Tr}(HZ^2).
\end{aligned}
$$

Here $t^A$ is the dual matrix for $2\operatorname{Tr}$. The traceless projector removes no term because both commutators are traceless. In expanding the last trace, the first and last terms cancel by odd cyclicity and the middle terms give $\operatorname{Tr}((XY-YX)Z^2)$.

For $N\ge m$ in the complexified algebra of the single simple group $SU(N)$, take independent odd coefficients $\zeta,\psi_j,\xi_j$ and set

$$
Z=\zeta H+
\sum_{\substack{3\le j\le m\\\mathrm{matrix\ rows}}}
(\psi_j E_{1j}+\xi_j E_{j1}).
$$

Then $\operatorname{Tr}(HZ)=2\zeta$ and $\operatorname{Tr}(HZ^2)=\sum_{\substack{3\le j\le m\\\mathrm{matrix\ rows}}}\psi_j\xi_j$. The coefficient of $\zeta\prod_{j=3}^m\psi_j\xi_j$ at order $2m-3$ is

$$
\begin{aligned}
&4(d!)^2 P_k(d,0)\,\frac1i\,\frac{k!}{2^k}
  \left(\frac{g}{32\pi^2}\right)^{2m-3}\\
&\qquad=-i
\frac{2m((m-1)!)^2(m-1)^{2m-3}(m-2)!}{2^{m-2}(2m-2)!}
\left(\frac{g}{32\pi^2}\right)^{2m-3}.
\end{aligned}
$$

It is nonzero at nonzero coupling. Evaluation on complex matrix units detects a polynomial identity on the compact real form by complexification. The example establishes attainment for this bracketing with a single simple gauge group at each arity.

## Reproduction

Run from this directory with Python 3.10 or later, standard library only. The concatenated output is [checks.log](checks.log).

~~~sh
python3 -B rank.py
python3 -B odd.py
python3 -B jets.py
python3 -B colour.py
python3 -B combined.py
~~~

* [rank.py](rank.py) computes independence of the difference forms by acyclicity in each coordinate for axis polarizations, including holomorphic slots. The two-loop negative control assigns inconsistent polarizations within one trace.
* [odd.py](odd.py) expands the functional delta, propagator, left odd derivatives and ordered integrations as exterior polynomials.
* [jets.py](jets.py) compares the full polynomial transfer to the factorial expression and separately distributes derivatives over individual future slots. Changing the displacement sign or omitting the Taylor factorial gives a different answer.
* [colour.py](colour.py) differentiates matrix powers by ordered placements and contracts the full dual matrix basis, including the traceless projection. The coefficient test combines these evaluations with the proven spatial scalar.
* [combined.py](combined.py) checks $m=N=3$ by contracting both complete quartic derivative tensors with the quadratic mediator before using the rank-one simplification. Each order of the old spokes gives $-2i(g/(32\pi^2))^3$.

## Additional fixed-rank test

[fixed.py](fixed.py) treats the [quartic construction](../../physics/gravitons/fixed.md) with the **new** factor on the left. The initial order of the two bases is reversed and their components differ from the quadratic test above. It keeps the two spectator momenta independent, checks all 45 pairs of derivative labels through total label eight and contracts the ordered colour tensors for three ranks. Run `python3 -B fixed.py | cmp - fixed.log`. See [results](fixed.log).
