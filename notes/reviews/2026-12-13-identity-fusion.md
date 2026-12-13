# Fourth-order perpendicular identity coefficient

The [opposite-minor calculation](../../explore/line-defects/4d-cs-crossing/fourth/k4/identity.md)
and [the swap calculation](2026-12-13-swap-fusion.md) give equality with the determinant comparison at a right angle for the two identical prescribed quantum lines. My [independent check](2026-12-13-identity-fusion.py) reads the two vector fields and the five perpendicular contributions in the [assembly](../../explore/line-defects/4d-cs-crossing/fourth/assembly.json), and recomputes both columns. The [receipt](2026-12-13-identity-fusion.json) records the result, in order swap and identity,
$$
\left(
 \frac{N^3}{64}+\frac N{48}-\frac7{24N}-\frac1{6N^3},
 \quad -\frac{3N^2}{64}+\frac{13}{96}+\frac7{24N^2}+\frac1{24N^4}
\right).
$$
This review uses the preceding order-four Gaussian and color conventions. It does not assume the determinant equation as an input to the integrals.

## Opposite signs from the Gaussian

Use the symbols $A,B,C,D$ for the four paired magnitudes in the
[assembly](../../explore/line-defects/4d-cs-crossing/fourth/assembly.md).
Set the direct exchange position to zero on each line. With ascending attachment positions $u_0<u_1$ on the first and $w_0<w_1$ on the second, weight the integrand by $\operatorname{sgn}u_0\operatorname{sgn}w_1$. The three slot signs are $(1,-1,-1)$ and $(1,1,-1)$. Contracting these against the chamber matrix gives the negative of the mixed moment in the opposite-minor calculation,
$$
 -E=2A-2C-D.
$$
For a positive two-by-two quadratic form with matrix $H$ and $\delta=(-1,1)^t$, the integral of $\operatorname{sgn}(u_i)\delta^tu$ against $\exp(-u^tHu)$ on $\delta^tu>0$ is
$$
 \frac{\sqrt\pi}{2\sqrt{\det H}}\,
 \frac{\delta^t H^{-1} e_i}{\sqrt{(H^{-1})_{ii}}}.
$$
Indeed joint negation makes this half the full-plane integral. Completing the square at fixed $u_i$ leaves a first absolute moment. In the resistance notation of the swap review, after removing the common scale the factors for the two lines are
$$
 -\frac{\sqrt\pi\, a}{2GW\sqrt Y},
 \qquad
 \frac{\sqrt\pi\, b_0}{2GQ\sqrt T},
 \quad a=xW+tv,\quad b_0=sQ+yv,\quad T=\partial_tG.
$$
For the second factor I rebuilt the opposite gap block from the scaled paired conductances, obtaining $ZT-b_0^2=GQ$. Restoring the common normalization gives
$$
 \frac{16\pi^2}{3}E=
 2\int_{\rm pr}\frac{vz^2(G-zZ)ab_0}{G^4WQ\sqrt{YT}}.
$$
Integrate in $z$ using $\partial_z(z^3/G^3)=3z^2(G-zZ)/G^4$. The two endpoints vanish because $Y,T$ increase linearly. The two terms from differentiating the inverse square roots coincide by $(x,y,z,s,v,t)\mapsto(s,t,z,x,v,y)$. Thus adding the other path integral $L$ gives the integrated numerator
$$
 (x+v)y\left[\frac{y^2Y^2}{6}+\frac{yY(p'_1+p'_2)}{2}+p'_1p'_2\right]
 +\frac23vz^3ab_0
$$
over $G^3QY^{3/2}\sqrt T$. Indeed the path's central quadratic is $Q(s+z+x+v)-(x+v)^2=T$, with the same split terms $p'_1,p'_2$ as for the adjacent path.

## Verification of the divergences

I verified both denominator-cleared equations over the integers. The same separate convergence test as in the [swap review](2026-12-13-swap-fusion.md#a-termwise-projective-proof-of-the-boundary) applies. Component by component, I tested every differentiated numerator and every nonzero logarithmic derivative term, the decay at infinity in that coordinate, and the actual trace after setting that coordinate to zero.

| Variables | Field terms | Cleared terms | Differentiated pieces | Nonzero normals | Twice the decay exponents |
|---|---:|---:|---:|---|---|
| $x,y,z,s,v,t$ | 943 | 2241 | 25 | $x,v,t$ | $2,1,2,2,2,3$ |
| $x,y,z,s,v$ | 159 | 315 | 22 | $y,z$ | $2,3,2,2,2$ |

All subset excesses for the differentiated pieces and for the restricted faces are at least $1/2$. Homogeneity permits a different fixed coordinate for each one-variable integration. Hence only the negative traces contribute. The first identity integrates three times the sum of the displayed numerator and its image under $(x,z)\leftrightarrow(v,s)$. The two integrals agree, giving a factor six. The second identity integrates the symmetrized $t$ trace. Therefore
$$
 L+\frac{16\pi^2}3 E=-\frac{I_{xv}+I_t}{6},
 \qquad I_t=-I_{ty}-I_{tz}.
$$

I checked the [parallel-pair derivation](../../explore/line-defects/4d-cs-crossing/fourth/k4/xv.md) and replayed its five inner primitives and outer primitive against the common face. The degree-three polynomial in the angle contributes $15(\pi/2)^4-16(\pi/2)^2$. In the remaining cotangent integral, integrating by parts against $\log\sin A$ and expanding its cosine series gives an odd-index sum $\sum_{j\text{ odd}}j^{-3}$, including the positive sign before the multiplier $-14$. The lower endpoint of the primitive subtracts $81/2$. I obtain
$$
 I_{xv}=\frac{15\pi^4}{16}-4\pi^2-\frac{49}{4}\zeta(3)-\frac{81}2 .
$$

## Direct calculation on $t=y=0$

In the reciprocal simplex coordinates $a,b,c,d$ of the [face proof](../../explore/line-defects/4d-cs-crossing/fourth/k4/t.md), the numerator becomes $33a+21b-42c$ with cyclically invariant measure. Its integral is three times the mass. Fix $A=a+b$, $B=a+d$. The remaining range of $a$ has length $\min(A,1-A,B,1-B)$ and unit Jacobian. Reflection of each coordinate and exchange of the pair reduce the mass to
$$
 8\int_0^{1/2}\!\sqrt{\frac A{1-A}}
 \left(\frac\pi2-2\arcsin\sqrt A\right)dA
 =16\int_0^{\pi/4}\sin^2 u\left(\frac\pi2-2u\right)du
 =\frac{\pi^2}2-4 .
$$
Thus $I_{ty}=3\pi^2/2-12$.

## A separate integration of the $t=z=0$ face

I also checked the curved-domain integration by parts in the face proof. In the upper boundary term put $L=\rho+(1-\rho^2)b/\rho$. The leading differential is $-20b\,db/\sqrt{1-\rho^2}$ with error bounded uniformly by a constant times $\sqrt{1-\rho^2}\,db$. This cancels the singular endpoint in the primitive after integration.

Here is an alternative calculation without truncating the domain. Fix $y=1$ instead. Then $G=x(s+v+sv)$, $Y=x(s+v)$ and $T=(s+1)x+s+v+sv$. Set $a=\sqrt{1+s}$, $b=\sqrt{1+v}$ and $w=ab$. Integrating $x$ by the substitution $\sqrt{x(s+1)/T}$ gives
$$
 \int_0^\infty \frac{dx}{(x+1+v)\sqrt{xT}}
  =\frac2b\operatorname{artanh}(1/w).
$$
Use $u=b^2-1$, $V=w^2-1$ and $s=(V-u)/(1+u)$. The remaining integral is
$$
 4\int_1^\infty\!\frac{w\operatorname{artanh}(1/w)}{V^3}\,dw
 \int_0^V \frac{u^2(8s^2-su-15s-u)}{1+u}
             \frac{du}{\sqrt{u^2+V}} .
$$
The inner variable $q=u+\sqrt{u^2+V}$ replaces the radical differential by $dq/q$. Write $r=w-\sqrt V$. Then
$$
 w=\frac{1+r^2}{2r},\qquad q_1=\frac{1-r^2}{2r},\qquad q_2=q_1/r .
$$
The replay extracts the simple poles at $0,w-1,-w-1$ and integrates the other partial fractions rationally. The inner integral is
$$
 \frac{(r-1)^7(r+1)(r^2+28r+1)}{16r^4(r^2+1)}
 +\left(29w^2+23-\frac{8w^4+39w^2+5}{w}\right)\log r .
$$
In particular both the endpoint ratio $q_2/q_1$ and the endpoint ratio of $(q-w+1)/(q+w+1)$ are $1/r$.

Put $d=1+r$ and define
$$
 M=\frac{19}{2}-\frac{64}d+\frac{168}{d^2}-\frac{208}{d^3}+\frac{104}{d^4},
 \quad N=14+\frac{24r^2-108r-28}{d^3},\quad
 U=-\frac{r(19r^2+12r+19)}{d^4}.
$$
After changing $w$ to $r$ and reversing the limits, the outer integral equals
$$
 \int_0^1\log\frac{1+r}{1-r}
 \frac{d}{dr}\left[\left(M-\frac{27}2\right)\log r+N\right]dr .
$$
Both endpoint products vanish since $N(1)=0$ and the first log vanishes linearly at zero. After integration by parts the integrand reduces to
$$
 \frac{27\log r}{1-r^2}+\frac{d}{dr}(U\log r)
 +\frac{47}{d^2}+\frac{78}{d^3}-\frac{78}{d^4}.
$$
Here $U(0)=0$. The first term sums to $-27\sum_{j\ge0}(2j+1)^{-2}$. The last three integrate to $30$. This proves $I_{tz}=30-27\pi^2/8$.

## Consequence

Combining the three values gives
$$
 L+\frac{16\pi^2}3 E
 =-\frac{5\pi^4}{32}+\frac{49}{24}\zeta(3)+\frac{17\pi^2}{48}+\frac{39}4 .
$$
The replay eliminates $L$ by this formula, $J$ by the swap identity and $D$ by the unrestricted mixed mass. All remaining $A,B,C$ coefficients vanish in both columns of the assembled quantum crossing. This establishes the right-angle specialization only.

~~~sh
python3 -B notes/reviews/2026-12-13-identity-fusion.py | cmp - notes/reviews/2026-12-13-identity-fusion.json
~~~
