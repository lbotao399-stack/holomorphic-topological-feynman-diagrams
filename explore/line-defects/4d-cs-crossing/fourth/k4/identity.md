# Completing the fourth-order perpendicular crossing

For the identical defining lines in the [quantum-line prescription](../../quantum-line/README.md) and a right angle, the [ordinary graphs and derivative insertions](../assembly.md) give
$$
\boxed{\begin{aligned}
 z^4[\hbar^4]R(z,\pi/2)
={}&\left(\frac{N^3}{64}+\frac N{48}
               -\frac7{24N}-\frac1{6N^3}\right)P\\
 &+\left(-\frac{3N^2}{64}+\frac{13}{96}
               +\frac7{24N^2}+\frac1{24N^4}\right)I .
\end{aligned}}
$$
Here $N\ge2$ and $z$ is the spectral separation. This proves agreement of **both** tensor coefficients with the determinant calculation at this angle by integration of the original diagrams. The [swap calculation](swap.md) proved the first coefficient. We now obtain the second using two further polynomial divergences. The ordinary coefficient follows by subtracting $8\gamma[(N/4-1/N)P+(1/4+1/(2N^2))I]$, with $\gamma=N^2/144+N^2/(48\pi^2)+1/24$. At $N=2$ the entire corrected answer at this order is $3I/128$. The calculation leaves the general transverse angle in [convergent series form](../assembly.md).

[Replay](identity.py) · [Certificate checks](identity.json) · [First field](identity-field.json) · [Second field](t-field.json)

## 1. Isolating the other mixed moment

Use the four perpendicular interleaved magnitudes $A,B,C,D$ from the [assembly](../assembly.md#perpendicular-coefficient). Write
$$
 M=2A+4B+2C+D=\frac1{4\pi^2}-\frac1{48},\qquad
 E=M-4A-4B .
$$
Then $4B-2C-D=M-6A-2E$. Let $L$ be the two-leaf integral from [the three-vertex paths](../path_right.md). Using the swap relation, it remains to evaluate
$$
 L+\frac{16\pi^2}{3}E.
$$

Throughout the integrations, use $x,y,z,s,v,t$ as **resistances** on edges $03,13,23,12,01,02$, so $z$ here denotes edge $23$. We retain [the common six-edge chart](swap.md#1-a-common-six-edge-calculation), with
$$
 Q=x+y+v,\quad W=s+t+v,\quad
 Y=\partial_yG,\quad Z=\partial_zG,\quad T=\partial_tG,\quad
 X=\partial_xG,\quad S=\partial_sG.
$$
Set $a=xW+tv$, $b=tQ+vx$ and $b_0=Z-b=sQ+vy$. Use the positive projective measure with density
$$
 d\mu=\frac{3}{8\pi^2}
 \frac{vz^2(G-zZ)Z}{G^4 W Q}\,d{\rm vol}_{\rm pr}.
$$
Its total mass is $M$, by the mixed boundary integral in [the swap proof](swap.md). The two triples of relative weights for inserting the direct exchange first, between, or last are
$$
 \frac12(1-l,\ l+r,\ 1-r),\qquad
 \frac12(1-m,\ m+n,\ 1-n),
$$
where
$$
 l=\frac a{\sqrt{YZ}},\quad r=\frac{Z-a}{\sqrt{XZ}},\qquad
 m=\frac b{\sqrt{SZ}},\quad n=\frac{b_0}{\sqrt{TZ}} .
$$
These follow from rationalizing the [two perpendicular gap moments](../paired.md) with the leaf order fixed. For example the direct-first weight is from $(\sqrt Z-a/\sqrt Y)/(GW)$, the last one by exchanging the leaves, and the gap between them takes the complementary weight. Equivalently the first two extreme indices on the first line are $2,1$ when the direct exchange is first, $0,1$ when it is between, and $0,2$ when it is last. Substituting these three cases into the gap formula gives the same triples.

The nine magnitudes are integrals of the products of the two triples against $d\mu$. In particular $A$ uses both first and $B$ uses first and between. Average over exchanging the two lines and reversing both orders. These symmetries of the measure leave
$$
 E=\int \tfrac12(l\,n+r\,m)\,d\mu=\int l\,n\,d\mu.
$$
Thus
$$
 E=\frac{3}{8\pi^2}\int_{\rm pr}
   \frac{vz^2(G-zZ)a b_0}{G^4 WQ\sqrt{YT}} .
$$
The factor $z^2(G-zZ)/G^4$ is one third the derivative of $z^3/G^3$. For each fixed set of other variables both boundary terms vanish, with decay at infinity from $(YT)^{-1/2}$. The derivative terms are positive after integration by parts and are exchanged by $(x,y)\leftrightarrow(s,t)$ with $v,z$ fixed. Since $\partial_zY=W,\ \partial_zT=Q$, this gives
$$
 \frac{16\pi^2}{3}E=\int_{\rm pr}\frac{F_E}{G^3 Q Y^{3/2}\sqrt T},
 \qquad F_E=\frac23 vz^3 a b_0 .
$$

## 2. The opposite minors

Apply the same change of path variables as in [the swap proof](swap.md). In the two-leaf term the arc length is now $x+v$ and the quadratic is
$$
 T=(x+v+s+z)Q-(v+x)^2 .
$$
Using $p'_1=s[v(t+z+x)+tx]$ and $p'_2=za$, the path gives
$$
 L=\int_{\rm pr}\frac{F_L}{G^3 Q Y^{3/2}\sqrt T},
 \qquad F_L=(x+v)y
 \left(\frac{y^2Y^2}{6}+\frac{yY(p'_1+p'_2)}2+p'_1p'_2\right).
$$
Let $\sigma$ simultaneously interchange $x,v$ and $s,z$. It preserves $G,Q,Y,T$. Put $F=F_L+F_E$. The [polynomial field](identity-field.json) has the same encoding as in the swap calculation, now divided by its listed scale 480. It satisfies
$$
 \operatorname{div}\left(\frac{P}{G^3 Q\sqrt{YT}}\right)
 =\frac{3(F+F\circ\sigma)}{G^3 Q Y^{3/2}\sqrt T}.
$$
One construction uses lower triangular infinitesimal congruences on
$$
 \begin{pmatrix}
 Q&-v-x&-x\\
 -v-x&x+v+s+z&x+z\\
 -x&x+z&t+x+z
 \end{pmatrix}.
$$
Its determinant is $G$ and its first two leading principal minors are $Q,T$. For the second field below one imposes tangency to $t=0$. Both identities are checked directly after clearing the denominators. The replay verifies the [strict prefix inequalities and normal trace conditions](swap.md#2-a-polynomial-divergence-and-its-boundary) also for the five-variable calculation, with the small-set tests in the corresponding dimension. The compact cutoff proof applies to both divergences.

Only the $x,v,t$ normal components survive. They are
$$
\begin{aligned}
 P_x|_{x=0}&=\frac{t^2v^2}{10}
 (90svy+249svz+90sy^2+90vy^2-371vyz-72vz^2),\\
 P_v|_{v=0}&=-\frac{3st^2x^2}{10}(2sx+89xz+15y^2),\\
 P_t|_{t=0}&=-2v^2x^2(-s^2x-2svx-3svz+2vxz).
\end{aligned}
$$
On the last face averaging with $\sigma$ replaces the numerator by $x^2v^2[xs^2+vz^2+3(x+v)sz]$. With the common denominator $G^3Q\sqrt{YT}$, let $I_{xv}$ denote the first two integrals together and $I_t$ the third. Integration of the divergence has the outward sign minus. The factor from the sum of the two equal bulk integrals on the right is six. The [two parallel pairs](xv.md) and the [second divergence](t.md) give
$$
\begin{aligned}
 I_{xv}&=\frac{15\pi^4}{16}-4\pi^2-\frac{49}4\zeta(3)-\frac{81}2,\\
 I_t&=\frac{15\pi^2}8-18,\\
 L+\frac{16\pi^2}{3}E
 &=-\frac{I_{xv}+I_t}{6}
 =\boxed{-\frac{5\pi^4}{32}+\frac{49}{24}\zeta(3)
                  +\frac{17\pi^2}{48}+\frac{39}4}.
\end{aligned}
$$

## 3. Both channels

For the parameters $u,v$ of [the perpendicular assembly](../assembly.md#perpendicular-coefficient) the swap calculation gives $u=0$. Using $4B-2C-D=M-6A-2E$ yields
$$
 v-3u=-\frac{3}{8\pi^2}\left(L+\frac{16\pi^2}{3}E\right)
   -\frac{15\pi^2}{256}+\frac{49\zeta(3)}{64\pi^2}
   +\frac{17}{128}+\frac{117}{32\pi^2}=0.
$$
Hence the entire comparison difference $N(N^2-4)uP+[3u+(N^2-1)v]I$ is zero, proving the matrix in the first section. The identities use the definite integrals in the chosen heat gauge. They do not require separate closed values of the individual interleavings or the individual paths.

Run from this directory with Python and SymPy.

~~~sh
python3 -B swap.py
python3 -B xv.py
python3 -B t.py
python3 -B identity.py
~~~
