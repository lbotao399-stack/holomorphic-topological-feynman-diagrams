# The two individual ordered two-vertex bulk graphs

Keep the original straight Wilson lines, trace pairing, spectral separation
$z$, and angle $0<\theta<\pi$. Let the two bulk vertices be $U,V$.
There are two inequivalent endpoint orders: $U,V$ on both lines, and
$U,V$ on the first line with $V,U$ on the second. The former traced
calculation integrated their sum. Both individual integrals are evaluated
here from their original propagators.

The existing $H(\theta)$ is the unrestricted two-vertex scalar integral
in [cubic-trace.md](../cubic-trace.md). The existing $p_0(\theta)$ is the
fully evaluated elementary function in
[angular-exchanges.md](../angular-exchanges.md). In that notation the
two ordered scalar integrals, before color and $\hbar^3$, are

$$
\boxed{\begin{aligned}
\text{same order}={}&\frac1{4z^3}\left[
 H(\theta)+\frac7{18}-\frac\theta\pi+\frac{\theta^2}{\pi^2}
 -\frac1{3\pi^2}-\frac{p_0(\theta)+p_0(\pi-\theta)}3\right],\\
\text{opposite order}={}&\frac1{4z^3}\left[
 H(\theta)-\frac7{18}+\frac\theta\pi-\frac{\theta^2}{\pi^2}
 +\frac1{3\pi^2}+\frac{p_0(\theta)+p_0(\pi-\theta)}3\right].
\end{aligned}}
$$

These formulas contain no unknown probability or integral. In particular,
at a perpendicular crossing they are respectively

$$
\boxed{\frac1{z^3}\left(\frac1{48}-\frac1{4\pi^2}\right),
\qquad
\frac1{z^3}\left(\frac1{4\pi^2}-\frac1{48}\right).}
$$

Their complete colors, with $P,I,c=P-I/N$ as before, are

$$
\boxed{2P-2NI,\qquad (2-N^2)P-NI.}
$$

The perpendicular untraced contribution of these two graphs is therefore

$$
\boxed{\frac{N^2}{z^3}\left(\frac1{48}-\frac1{4\pi^2}\right)c.}
$$

Its double trace is zero, explaining why this contribution is invisible
in the former perpendicular trace calculation. No determinant-fusion
result enters the integrations below.

## 1. Keep the endpoint inequalities in the original Gaussian integral

Use the earlier Schwinger parameters $A\lambda,A(1-\lambda)$ for line
one and $B\mu,B(1-\mu)$ for line two, the central parameter $k$, and
$f=\lambda(1-\lambda)$, $g=\mu(1-\mu)$. The tangent directions are
$u_1=(1,0)$ and $u_2=(\cos\theta,\sin\theta)$; their counterclockwise
normals are $n_1,n_2$. Write the relative real bulk position as $R$.
The earlier Gaussian matrix and its determinant are

$$
G=kI+Af\,n_1n_1^{\mathsf T}+Bg\,n_2n_2^{\mathsf T},\qquad
C=k+Af+Bg,\qquad
\det G=kC+ABfg\sin^2\theta.
$$

After integrating the common endpoint coordinate on each line, the
endpoint difference on that line is $u_i\cdot R$ plus an independent
centered Gaussian. The noise variances are $1/(2Af)$ and $1/(2Bg)$.
Call these endpoint differences $S_1,S_2$ only in the derivation below.
Their signs are the original Wilson ordering inequalities. The remaining
normal-position integrations are exactly those of the earlier bulk
calculation: its two real numerator factors become
$d_1=n_1\cdot R$ and $d_2=n_2\cdot R$ times the same spectral factors.
The endpoint indicators depend only on $R$ and the two noises, so no
normal or spectral contraction is discarded.

The covariance of $R$ is $G^{-1}/2$. Direct inversion gives

$$
\begin{aligned}
\operatorname{var}S_1&=\frac{C(k+Af)}{2Af\det G},&
\operatorname{var}S_2&=\frac{C(k+Bg)}{2Bg\det G},&
\operatorname{cov}(S_1,S_2)&=\frac{C\cos\theta}{2\det G},\\
\operatorname{cov}(d_1,d_2)&=\frac{k\cos\theta}{2\det G},&
\operatorname{cov}(d_1,S_1)&=\frac{Bg\sin\theta\cos\theta}{2\det G},&
\operatorname{cov}(d_2,S_2)&=-\frac{Af\sin\theta\cos\theta}{2\det G},\\
\operatorname{cov}(d_1,S_2)&=\frac{(k+Bg)\sin\theta}{2\det G},&
\operatorname{cov}(d_2,S_1)&=-\frac{(k+Af)\sin\theta}{2\det G}.&&
\end{aligned}
$$

For any centered jointly Gaussian $X,Y,S_1,S_2$, integration by parts
twice evaluates $\mathbb E[XY\operatorname{sgn}S_1\operatorname{sgn}S_2]$.
The only sign-function derivatives required are the Gaussian expectations
of $4\delta(S_1)\delta(S_2)$ and
$2\delta'(S_i)\operatorname{sgn}S_{3-i}$; they give the familiar
two-dimensional density at zero and its first conditional derivative.
Using the covariances displayed above, all terms reduce to

$$
\begin{aligned}
&\int e^{-R^{\mathsf T}GR}d_1d_2\,
 \mathbb E[\operatorname{sgn}S_1\operatorname{sgn}S_2\mid R],d^2R\\
&\quad=\frac{k\cos\theta}{(\det G)^{3/2}}
 \arcsin\!\left(\cos\theta
 \sqrt{\frac{ABfg}{(k+Af)(k+Bg)}}\right)
 -\frac{\sin^2\theta\sqrt{ABfg}}{C\det G}.
\end{aligned}
$$

Without the sign factors the same integral is
$\pi k\cos\theta/[2(\det G)^{3/2}]$. Simultaneously reversing all real
Gaussian variables shows that terms with just one sign factor vanish.
The two same-sign chambers therefore each have one quarter of the sum
of these two integrals; the two opposite-sign chambers each have one
quarter of their difference.

The spectral Gaussian integration and radial scale integration are
unchanged. To make the normalization explicit, before the last real
Gaussian moment is inserted, the unrestricted scalar integral is

$$
\frac{\bar z^3}{4\pi^2}\int
 \frac{(AB)^{5/2}\sqrt{fg}\,kC^2}
 {(A+B)^3D^3}
 e^{-|z|^2AB C/((A+B)D)}
 \left[\int e^{-R^{\mathsf T}GR}d_1d_2\,d^2R\right]
 dA\,dB\,dk\,d\lambda\,d\mu,
$$

where $D=C+AB(\lambda-\mu)^2/(A+B)$ as in the earlier calculation.
Substitution of the unrestricted moment reproduces exactly the earlier
$H(\theta)/z^3$, including its sign and normalization.

## 2. The signed difference has the same correlation marginal

Put $A=rx$, $B=r(1-x)$, $k=r\kappa$, and then
$q=xf/[xf+(1-x)g]$, $t=\kappa/[xf+(1-x)g]$. The original scale integral
$\int_0^\infty r^2e^{-br}dr=2/b^3$ removes $D^3$.
The two remaining line shares integrate to one. Write $S(\theta)/z^3$
for the unrestricted integral with the two sign factors inserted. The
calculation just performed gives

$$
\begin{aligned}
S(\theta)=\frac1{2\pi^2}\int_0^1dq\int_0^\infty dt\,
\bigg[&\frac{t^2\cos\theta}{(t+1)\sqrt{q(1-q)}}
 \frac{\arcsin\!\left(\cos\theta\sqrt{
 q(1-q)/[(t+q)(t+1-q)]}\right)}
 {[t(t+1)+q(1-q)\sin^2\theta]^{3/2}}\\
&-\frac{t\sin^2\theta}
 {(t+1)^2[t(t+1)+q(1-q)\sin^2\theta]}\bigg].
\end{aligned}
$$

This double integral is a new original-bulk representation; it is not
obtained by subtracting exchange graphs from a complete crossing.
Set

$$
\rho=\sqrt{\frac{q(1-q)}{(t+q)(t+1-q)}},\qquad
u=2t+1=\sqrt{1+4q(1-q)(\rho^{-2}-1)}.
$$

The $t$ Jacobian is $|\partial t/\partial\rho|=
2q(1-q)/(u\rho^3)$. At fixed $\rho$, the remaining $q$ weight is

$$
\begin{aligned}
\int_0^1\frac{4(u-1)}{\rho u(u+1)^2}\,dq
&=\frac{4\rho}{(1-\rho^2)^2}
 \left[-(1+\rho^2)\log\rho-(1-\rho^2)\right]\\
&=\frac{1-\rho^2}{2}\,
 \frac{4\rho}{(1-\rho^2)^3}
 \left[-(1+\rho^2)\log\rho^2-2(1-\rho^2)\right].
\end{aligned}
$$

For a direct primitive, put $2q-1=\sin\phi/\sqrt{1-\rho^2}$ on the
upper half of the symmetric interval. Then
$u=\cos\phi/\rho$, $0\le\phi\le\arccos\rho$, and

$$
\begin{aligned}
\int_0^{\arccos\rho}\frac{d\phi}{\cos\phi+\rho}
&=-\frac{\log\rho}{\sqrt{1-\rho^2}},\\
\int_0^{\arccos\rho}\frac{d\phi}{(\cos\phi+\rho)^2}
&=\frac1{2\rho\sqrt{1-\rho^2}}
 +\frac{\rho\log\rho}{(1-\rho^2)^{3/2}}.
\end{aligned}
$$

Partial fractions of $(u-1)/[u(u+1)^2]$ give the stated weight. It is
precisely $(1-\rho^2)/2$ times the independently known normalized
correlation density. Therefore

$$
S(\theta)=\frac1{4\pi^2}\mathbb E\left[
 \frac{(1-\rho^2)^2\cos\theta}{\rho}
 \frac{\arcsin(\rho\cos\theta)}{(1-\rho^2\cos^2\theta)^{3/2}}
 -\frac{(1-\rho^2)\sin^2\theta}{1-\rho^2\cos^2\theta}
\right].
$$

Each term is integrable for every fixed transverse angle. Their
denominators are bounded away from zero by powers of $\sin\theta$;
the apparent division by $\rho$ is removable. This also provides an
integrable bound for exhausting the original positive Schwinger cutoffs
after all Gaussian contractions.

## 3. Complete evaluation by the original moment recurrence

Let $m_j=\mathbb E[\rho^{2j}]$ in this derivation, with $m_0=1$.
The original two-share beta integrals give

$$
j^2m_{j+1}-(j+1)^2m_j=-1,
\qquad
m_{j-1}-2m_j+m_{j+1}=\frac{2m_j}{j^2}.
$$

Insert the exact series
$(\arcsin x)^2=\tfrac12\sum_{j\ge1}4^jx^{2j}/[j^2\binom{2j}{j}]$.
Its second derivative satisfies

$$
\frac12\frac{d^2}{dx^2}(\arcsin x)^2
=\frac1{1-x^2}+\frac{x\arcsin x}{(1-x^2)^{3/2}}.
$$

Combining the two rational terms of the preceding expectation before
integration leaves its constant term $m_1-1$; at every positive even
power the moment second difference reduces the coefficient by the
displayed recurrence. Consequently the entire series sums to

$$
\boxed{S(\theta)=\frac1{12}-\frac1{\pi^2}
 +\frac1{\pi^2}\mathbb E[(\arcsin(\rho\cos\theta))^2].}
$$

The square expectation was evaluated directly in the exchange
calculation. Substituting that elementary formula gives, in full,

$$
\boxed{\begin{aligned}
S(\theta)={}&\frac16-\frac\theta\pi+\frac{\theta^2-1}{\pi^2}
+\frac{-\pi^2/3+2\pi\theta-2\theta^2}{\pi^2\sin^2\theta}\\
&+\frac{\theta(\pi-\theta)(\pi-2\theta)\cos\theta}
 {3\pi^2\sin^3\theta}
-\frac{(\pi-2\theta)\cos\theta}{\pi^2\sin\theta}\\
={}&\frac7{18}-\frac\theta\pi+\frac{\theta^2}{\pi^2}
-\frac1{3\pi^2}-\frac{p_0(\theta)+p_0(\pi-\theta)}3.
\end{aligned}}
$$

Each same-order chamber is $(H+S)/(4z^3)$ and each opposite-order
chamber is $(H-S)/(4z^3)$. Vertex exchange pairs the two chambers of
each type. Its graph factor $1/2$ cancels that multiplicity, leaving
one copy of each coefficient in the first display.

## 4. An independent perpendicular integration

At $\theta=\pi/2$, the two relevant real Gaussian pairs decouple.
The signed real numerator integral is
$-\sqrt{ABfg}/[C(k+Af)(k+Bg)]$.
Without the correlation marginal or its moments, the original
same-order integral becomes

$$
-\frac1{8\pi^2z^3}\int_0^1dq\int_0^\infty
 \frac{t\,dt}{(t+q)(t+1-q)(t+1)^2}.
$$

Integrate $q$ first, then set $v=t/(1+t)$:

$$
\begin{aligned}
\int_0^1dq\int_0^\infty
 \frac{t\,dt}{(t+q)(t+1-q)(t+1)^2}
&=\int_0^\infty
 \frac{2t\log((t+1)/t)}{(2t+1)(t+1)^2}\,dt\\
&=2\int_0^1\frac{-v\log v}{1+v}\,dv
=2-\frac{\pi^2}{6}.
\end{aligned}
$$

This gives $1/48-1/(4\pi^2)$ independently of the general-angle
correlation summation, and its negative for the opposite chamber.

The endpoint moment already established from the original density is
$\mathbb E[(\arcsin\rho)^2]=2/3-\pi^2/36$. Bounded convergence in
the signed expectation therefore gives

$$
S(0^+)=S(\pi^-)=\frac1{18}-\frac1{3\pi^2}.
$$

Together with $H(0^+)=1/6$ and $H(\pi^-)=-1/6$, this determines
the four finite endpoint limits without subtracting singular trigonometric
expressions:

| Angle limit | $z^3$ times same-order integral | $z^3$ times opposite-order integral |
|---|---|---|
| $0^+$ | $1/18-1/(12\pi^2)$ | $1/36+1/(12\pi^2)$ |
| $\pi^-$ | $-1/36-1/(12\pi^2)$ | $-1/18+1/(12\pi^2)$ |

Reflection interchanges the two chambers with a minus sign, since
$H(\pi-\theta)=-H(\theta)$ and $S(\pi-\theta)=S(\theta)$.

## 5. Full color contractions and the independently checked trace

The internal adjoint edge contracts the two cubic tensors to
$\operatorname{tr}([t_a,t_b][t_d,t_e])$. Thus the two complete colors are

$$
\begin{aligned}
\sum_{a,b,d,e}\operatorname{tr}([t_a,t_b][t_d,t_e])
 t^at^d\otimes t^bt^e&=2P-2NI,\\
\sum_{a,b,d,e}\operatorname{tr}([t_a,t_b][t_d,t_e])
 t^at^d\otimes t^et^b&=(2-N^2)P-NI.
\end{aligned}
$$

The scalar generator commutes, so summing over the full matrix-unit
basis produces exactly the same tensors as the traceless basis. For
the first tensor the four expanded trace words give $P,NI,NI,P$ with
signs $+,-,-,+$. For the second they give $P,N^2P,NI,P$ with those same
signs. This proves every coefficient at symbolic rank. The replay also
contracts every full matrix entry independently at ranks two, three,
and four.

Their sum, including the individual integrals, is

$$
\boxed{\frac1{4z^3}\left[
H(\theta)((4-N^2)P-3NI)+N^2S(\theta)c\right].}
$$

Both colors have double trace $-2N(N^2-1)$. Hence the complete traced
answer is $-N(N^2-1)H(\theta)/z^3$, exactly the independently obtained
earlier bulk trace.

## 6. Comparison with the previously inferred complete crossing

Only after the two original integrations and colors are fixed, subtract
them and the independently integrated six exchanges from the earlier
determinant-fusion crossing. The difference is the nonzero,
angle-independent tensor

$$
\boxed{\frac1{z^3}\left[
\frac{N^2}{36}+\frac{N^2}{12\pi^2}+\frac16\right]c.}
$$

This is a comparison residual, not an integrated graph. The separate
[remaining-topology calculation](remaining_topologies.md) evaluates the
bulk triangle and four-vertex graph as complete propagator forms,
including ghosts, and proves both zero before integration. It gives
the complete ordinary cubic graph sum and an independent nonzero
Yang--Baxter defect. Quantum corrections to the definition of the line
remain a separate gate. The comparison is not imposed as a
normalization condition in either calculation.

~~~sh
python3 explore/line-defects/4d-cs-crossing/individual-bulk/verify_two_vertex.py
~~~
