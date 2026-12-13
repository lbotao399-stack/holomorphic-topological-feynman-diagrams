# The fourth-order swap coefficient at a right angle

The [assembled graph result](../assembly.md) at $\theta=\pi/2$ contains the two quantities $A$ and $J$. Here $A$ is the positive magnitude of the interleaved graph with the direct exchange first on both lines and with both leaf orders ascending. The adjacent-pair integral $J$ is defined in the [three-vertex path calculation](../path_right.md). Their exact relation is
$$
\boxed{J-\frac{32\pi^2}{3}A
 =\frac{5\pi^4}{48}+\frac{7\zeta(3)}{12}
   -\frac{23\pi^2}{72}-\frac{15}{2}.}
$$
Consequently **the entire swap coefficient agrees with the determinant result at every rank at a right angle**. Indeed the parameter $u$ of the perpendicular assembly vanishes and
$$
\boxed{
[z^{-4}\hbar^4]\,R\big|_{P,\,\theta=\pi/2}
 =\frac{N^3}{64}+\frac N{48}-\frac7{24N}-\frac1{6N^3}.
}
$$
This denotes the coefficient of the tensor exchanging the two defining factors. The independent identity tensor also requires a second relation. We prove the integral identity first, without imposing the determinant equation or Yang–Baxter.

## 1. A common six-edge calculation

Use the complete graph on vertices $0,1,2,3$ with positive resistances
$$
(x,y,z,s,v,t)=(r_{03},r_{13},r_{23},r_{12},r_{01},r_{02}).
$$
The variable $z$ denotes a resistance only in this calculation. Write
$$
\begin{gathered}
 Q=x+y+v,\qquad W=s+t+v,\qquad
 G=\det\begin{pmatrix}Q&-v&-x\\-v&W&-t\\-x&-t&t+x+z\end{pmatrix},\\
 Y=\partial_y G,\quad Z=\partial_z G=QW-v^2,\quad S=\partial_s G,\qquad
 a=x W+tv,\qquad b=t Q+vx .
\end{gathered}
$$
Thus $G$ is the sum of products on complements of spanning trees. All projective integrals below use the positive orthant modulo common scale. A degree minus the number of variables is integrated in ordinary measure on the slice with one coordinate or one positive sum of coordinates fixed to one. Equivalently, multiply by a compact radial cutoff of unit logarithmic mass in the full orthant.

**The path.** In the [path resistance coordinates](../path_right.md), first combine the two split resistances into their sum. Substitute
$$
(X,Y_{\rm path},Z_{\rm path},W_{\rm path}+U_{\rm path},V,T)
   =(t,s,z,y,v,x).
$$
This gives the path determinant $Y$, the adjacent quadratic $Z$ and total cycle length $Q$. The two numerators of the path resistances $p_1,p_2$ are
$$
 b_1=v(t+z+x)+tx,\qquad p'_1=s b_1,\qquad p'_2=za ,
\qquad G=yY+p'_1+p'_2 .
$$
Integrating the split exactly and restoring the homogeneous factor $1/Q$ from rationalization of the endpoint denominator gives
$$
 J=\int_{\rm pr}\frac{F_J}{G^3 Q Y^{3/2}\sqrt Z},\qquad
 F_J=v y\left(\frac{y^2Y^2}6+\frac{yY(p'_1+p'_2)}2+p'_1p'_2\right).
$$
Equivalently this follows directly on $Q=1$.

**The mixed diagram.** In [the interleaved Gaussian](../paired.md), take the reciprocal conductances in edge-label order to be $(x,y,t,s,v,z)$. Both pairs of extreme local endpoint labels are $(2,1)$. Put $\Pi=xyzsvt$. In the notation of that calculation, the determinant $D$ times $\Pi$ becomes $z(G-z Z)$, and the full tree polynomial times $\Pi$ becomes $G$. The two-by-two gap blocks before normalization, multiplied by $\Pi$, have diagonals $(Z,Y)$ and $(Z,S)$, with off-diagonal magnitudes $a,b$. In particular
$$
 YZ-a^2=GW,\qquad SZ-b^2=GQ.
$$
The first positive gap vector in the perpendicular first moment has only the last component nonzero. Rationalization on that line gives the factor
$$
\frac{1}{\sqrt Y(\sqrt{YZ}+a)}
 =\frac{\sqrt Z-a/\sqrt Y}{GW},
$$
with the corresponding factor $(\sqrt Z-b/\sqrt S)/(GQ)$ on the second. Each restored factor of $\Pi^{3/2}$ cancels half the reciprocal-conductance Jacobian $\Pi^{-3}$. After the two perpendicular moments the remaining conductance factor is $D$ times the first four conductances divided by the squared full tree polynomial, hence $vz^2(G-zZ)$. Therefore
$$
 \frac{32\pi^2}3 A=
 \int_{\rm pr}\frac{vz^2(G-zZ)}{G^4 WQ}
      (\sqrt Z-a/\sqrt Y)(\sqrt Z-b/\sqrt S).
$$

Fix $v=1$ temporarily. In the $z$ variable $z^2(G-zZ)/G^4$ is one third the derivative of $z^3/G^3$. Both parenthesized factors are positive increasing functions of $z$. Their endpoint product is $Z$ at infinity and the primitive vanishes at zero. The boundary is
$$
 \frac13\int_{\rm pr,\,z\ {\rm omitted}}\frac{v}{WQ Z^2}
 =\frac13\int_1^\infty\!\!\int_1^\infty
 \frac{(W-1)(Q-1)}{WQ(WQ-1)^2}dW\,dQ
 =\frac13\sum_{n\ge1}\frac1{n(n+1)^2}
 =\frac{2-\pi^2/6}{3}.
$$
The two derivative terms coincide by exchanging vertices $2,3$. In the term with $a/\sqrt Y$ differentiated, the derivative uses $\partial_z Y=W$. For the part with the additional factor $b/\sqrt S$, exchange vertices $1,3$ to send $(v,z,a,S)$ to $(x,s,b_1,Z)$ and preserve $G,Q,Y,b$. Thus
$$
 \frac{32\pi^2}3 A=\frac{2-\pi^2/6}{3}
    +\int_{\rm pr}\frac{F_A}{G^3 Q Y^{3/2}\sqrt Z},\qquad
 F_A=\frac{-vz^3 a Z+xs^3 b_1 b}{3}.
$$
The integrated boundary is finite and the unexpanded derivative terms have fixed sign. After splitting, the two terms converge separately by the monomial test below.

## 2. A polynomial divergence and its boundary

Put $F=F_J-F_A$. The [polynomial certificate](swap-field.json) specifies six homogeneous degree-seven polynomials $P_i$. In the variable order $x,y,z,s,v,t$ each key is the list of six exponents. Divide the accompanying integer by 180. The polynomial identity they satisfy is
$$
\boxed{
 \operatorname{div}\left(\frac{P}{G^3 Q\sqrt{Y Z}}\right)
   =\frac{3F}{G^3 Q Y^{3/2}\sqrt Z}.
}
$$
Here $P$ is a six-component polynomial vector field. For checking the identity write $P(f)=\sum_i P_i\partial_i f$. The denominator-free form used in the replay is
$$
2GQYZ\operatorname{div}P -6QYZP(G)-2GYZP(Q)
 -GQZP(Y)-GQYP(Z)=6FGQZ.
$$
To construct such fields one may vary the symmetric matrix in $G$ by $L\mapsto ML+LM^t$ for lower triangular matrix units $M$. These linear fields preserve $G,Q,Z$ up to scalar multiples. Multiply by degree-six monomials, solve the displayed linear equation for their coefficients and set forbidden small-face monomials to zero. Only the resulting exact polynomial identity and boundary values are needed for verification.

For any nonempty proper set $B$ of edges let $\nu_B(f)$ be the least degree on those edges among the monomials of $f$. For each monomial $m$ of the separate numerators in Section 1, the replay verifies
$$
 |B|+\nu_B(m)-3\nu_B(G)-\nu_B(Q)
       -3\nu_B(Y)/2-\nu_B(Z)/2>0 .
$$
For every monomial of $P_i$ it verifies
$$
 |B|+\nu_B(m)-3\nu_B(G)-\nu_B(Q)
       -\nu_B(Y)/2-\nu_B(Z)/2-1_{i\in B}>0
$$
except for $B=\{i\}$ and zero exponent on edge $i$. These tests suffice by ordering all six coordinates and using consecutive ratios in logarithmic volume. In each denominator a monomial realizes all small-coordinate prefix minima simultaneously. This follows by the greedy tree rule for $G$ and its derivatives, and is also checked in all 720 orders. On the face $i=0$, the same proof uses prefixes containing $i$ first. Every zero-exponent trace monomial is integrable there.

For clarity, multiply by a smooth cutoff of the total length with compact support in $(0,\infty)$ and unit logarithmic mass. Integrate the divergence first on the orthant with every coordinate greater than $\epsilon$. The cutoff derivative integrates to zero in the limit by homogeneity of the degree $-5$ vector field and ordinary integrability on the compact angular slice. For monomials in $P_i$ divisible by edge $i$, the face at $i=\epsilon$ tends to zero. Its absolute mass is bounded by a constant times the integral of the corresponding absolute vector component divided by the coordinate $i$ over $\epsilon/2<i<\epsilon$, by positive coefficients in all denominators. The second prefix test ensures convergence. With exponent zero the denominator is bounded below by its restriction to the face, so dominated convergence gives exactly the normal trace. This justifies the face formula without a discarded corner contribution.

The only nonzero normal traces are
$$
\begin{aligned}
 P_x\big|_{x=0}&=-6t^2v^2y^2z,\\
 P_t\big|_{t=0}&=-\tfrac23 s v^2 x\,[7s v(x+z)+(7s+10v)x^2],\\
 P_v\big|_{v=0}&=-\tfrac23 s t^2 x^2(-23s+44y)(x+y).
\end{aligned}
$$
Call the three face integrals $I_x,I_t,I_v$ with these numerators after removing their respective constants $-6,-2/3,-2/3$ and with the common denominator $G^3 Q\sqrt{YZ}$ restricted to the face. The outward normal has negative sign, giving
$$
 \int_{\rm pr}\frac F{G^3 Q Y^{3/2}\sqrt Z}
 =2 I_x+\frac29(I_t+I_v).
$$

## 3. Integrating the three faces

Use $Q=1$ on each face. In the sums below $n=0,1,\ldots$, $k=n+3/2$ and $c_n=(n+1)(n+2)/2$. The tail functions on the positive half-integers are
$$
 H_k=\sum_{j\ge1}\left(\frac1j-\frac1{j+k}\right),\qquad
 Z_k=\sum_{j\ge0}\frac1{(j+k)^2},\qquad D_k=H_k/k .
$$
Thus $D_k=\int_0^1 -a^{k-1}\log(1-a)\,da$. These letters with subscripts denote scalar sums only.

### The face $v=0$

Write $\lambda=s/(s+t)$ and $\tau=st/(s+t)$, so $s=\tau/(1-\lambda)$ and $t=\tau/\lambda$. Here $y=1-x$, $Z=W$, $Y=W(x+z+\tau)$ and $G=W(x+z+\tau-x^2)$. The factor $s t^2\,ds\,dt/W^4$ becomes $(1-\lambda)\,d\tau\,d\lambda$. Integrating $\lambda$ replaces $(1-\lambda)(-23s+44y)$ by $-23\tau+22(1-x)$. Combine $z+\tau=b$ and integrate $\tau$ from zero to $b$. This gives
$$
 I_v=\int_0^1 dx\int_0^\infty db\
 \frac{x^2[22(1-x)b-23b^2/2]}{(x+b-x^2)^3\sqrt{x+b}} .
$$
Set $b=x(1-u)/u$. Expanding $(1-xu)^{-3}$ and using the two beta integrals gives
$$
 I_v=\sum_n c_n\left[
  \frac{22}{k^2(k+1)^2}-\frac{23}{(k+1)^2(k-1)k}\right].
$$

### The face $t=0$

Set $W=v/u$, $z=x(1-\eta)/\eta$ and $C=1-uv$. The ranges of $u,v,\eta$ are the unit interval and $0<x<1-v$. Then $Z=WC$, $Y=Wx/\eta$ and $G=Wx(C-x\eta)/\eta$. The density in $du\,dv\,dx\,d\eta$ is
$$
 \frac{v(1-u)\,\eta^{1/2}[7(1-u)v+(7+3u)x\eta]}
 {x^{1/2}\sqrt C(C-x\eta)^3}.
$$
Expand the last cubic denominator in $x\eta/C$ and integrate $x,\eta$. In the remaining integrals substitute $p=(1-v)/(1-uv)$. The two resulting integrals, apart from the coefficients from $x,\eta$, are
$$
\begin{aligned}
 \int_0^1\!\!\int_0^1 \frac{(1-p)^2 p^{k-1}}{1-pu}\,dp\,du
  &=D_{k-1}-2D_k+D_{k+1},\\
 \int_0^1\!\!\int_0^1 \frac{(7+3u)(1-p)p^k}{1-pu}\,dp\,du
  &=7(D_k-D_{k+1})+3\left(D_{k-1}-D_k-\frac1{k(k+1)}\right).
\end{aligned}
$$
Therefore
$$
 I_t=\sum_n c_n\left[
 \frac{7(D_{k-1}-2D_k+D_{k+1})}{(k-1)k}
 +\frac{7(D_k-D_{k+1})+3(D_{k-1}-D_k-1/[k(k+1)])}{k(k+1)}
 \right].
$$

### The face $x=0$

Now $y=1-v$. Write $\mu=v/W,\ \lambda=t/W,\ \eta=t/(t+z)$ with $\mu+\lambda<1$. Then $Z=W(1-\mu v)$, $Y=Wt(1-\lambda\eta)/\eta$ and $G=Wt(1-\mu v-\lambda\eta)/\eta$. Put $a=\mu v,\ b=\lambda\eta$ and change $s,t,z,v$ to $\mu,\lambda,a,b$. The integral becomes
$$
 I_x=\int_{a+b<1}
 \frac{\sqrt{ab}\,da\,db}{\sqrt{(1-a)(1-b)}(1-a-b)^3}
 \int_{\mu>a,\,\lambda>b,\,\mu+\lambda<1}
   \left(1-\frac a\mu\right)^2\left(1-\frac b\lambda\right)
   \frac{d\mu\,d\lambda}{\mu\lambda},
$$
where all variables are positive. Use odds coordinates
$$
 m=\frac{\mu}{1-\mu},\quad l=\frac{\lambda}{1-\lambda},\quad
 \frac{a}{1-a}=\alpha m,\quad\frac{b}{1-b}=\beta l,\quad w=ml.
$$
This gives $0<\alpha,\beta,w<1$ and $0<m<\infty$. The integral is
$$
 \int_{(0,1)^3}
 \frac{\sqrt{\alpha\beta w}(1-\alpha)^2(1-\beta)}
      {(1-\alpha\beta w)^3}\,d\alpha\,d\beta\,dw
 \int_0^\infty \frac{dm}{(1+\alpha m)(1+m)(m+w)}.
$$
With $f(w)=-\log w/(1-w)$, the inner rational primitive gives
$[f(w)-\alpha f(\alpha w)]/(1-\alpha)$. Expand the cubic denominator and use
$$
\begin{aligned}
 \int_0^1 w^{k-1} f(w)\,dw&=Z_k,\\
 \int_0^1\!\!\int_0^1
 \alpha^k(1-\alpha)w^{k-1} f(\alpha w)\,dw\,d\alpha
 &=\frac12\int_0^1 a^{k-1}(1-a)^2 f(a)\,da
 =\frac12\left(\frac1{k^2}-\frac1{(k+1)^2}\right).
\end{aligned}
$$
The result is
$$
 I_x=\sum_n\frac{c_n}{k(k+1)}
 \left[\frac{Z_k}{k(k+1)}-\frac1{2k^2}+\frac1{2(k+1)^2}\right].
$$
All cubic expansions have nonnegative terms before the displayed finite subtractions. The two signs of $I_v$ use separately convergent beta sums. For $I_x$ the positive $f(w)$ contribution alone is summable since $Z_k\le k^{-2}+k^{-1}$.

## 4. The final sum

Combine the three summands with multipliers $2,2/9,2/9$ on $I_x,I_t,I_v$. Define
$$
 B_k=\frac{7(H_k-1)}{12(k-1)^2}+\frac{16H_k-61}{72(k-1)}
 +\frac{16H_k+36Z_k-109}{72k}
 -\frac{14H_k+18Z_k+37}{24k^2}+\frac3{8k^3}.
$$
The combined summand, **including** $c_n$, equals
$$
 B_k-B_{k+1}+\frac{8H_k+6Z_k+15}{12k^2}-\frac1{4k^3}.
$$
This is a rational identity using $H_{k+1}=H_k+1/(k+1)$ and $Z_{k+1}=Z_k-1/k^2$. Since $H_k$ grows at most logarithmically, $B_k$ tends to zero. Extend the last two terms to start at $k=1/2$, subtracting their extra first value from $B_{3/2}$. The difference is $-41/6-\pi^2$ by $Z_{1/2}=\pi^2/2$, with $H_{1/2}$ canceling.

For the resulting sums over all positive half-integers,
$$
 \sum_k \frac{Z_k}{k^2}
 =\frac12\left[\left(\frac{\pi^2}{2}\right)^2+\frac{\pi^4}6\right],
 \qquad
 \sum_k\frac{H_k}{k^2}=\frac72\zeta(3).
$$
The first identity counts the triangular part of a double sum. For the second, extend $H_k$ by its defining series to negative half-integers. The recurrence gives $H_{-k}=H_{k-1}$ for positive half-integers by starting at $k=1/2$. On the full half-integer lattice,
$$
 \sum_k\frac{H_k}{k^2}
 =\sum_{j\ge1}\frac1{j^2}\sum_{k\in\mathbb Z+1/2}
       \left(\frac1k-\frac1{k+j}\right)=0.
$$
The inner sum vanishes by translation. The absolute inner sum of differences is bounded by a constant times $1+\log(1+j)$, by separating the interval between the two poles and the two exterior tails. Thus pairing $k,-k$ is legitimate and proves the second identity since $\sum_{k>0} k^{-3}=7\zeta(3)$.

Inserting these sums gives
$$
 2 I_x+\frac29(I_t+I_v)=
 \frac{5\pi^4}{48}+\frac{7\zeta(3)}{12}
 -\frac{3\pi^2}{8}-\frac{41}{6}.
$$
Subtracting the mixed boundary $(2-\pi^2/6)/3$ proves the claimed relation and the vanishing of $u$.

[Proof replay](swap.py) · [Checks](swap.json) · [Divergence certificate](swap-field.json)
