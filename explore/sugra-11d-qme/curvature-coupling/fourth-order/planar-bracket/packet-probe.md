# A real momentum test that isolates six loops

The [reduced cubic](README.md) has two real wave-packet tests with **identical two- and four-loop responses**. At six loops their relative Taylor coefficients differ by a factor $5/4$. For the second test the bare four-loop and six-loop contacts each reverse the sign of a coefficient of the logarithm. The logarithm here is taken after smearing and normalization. It includes products of lower-order responses.

Use $s=\lambda g>0$, $d=-\operatorname{tr}M^2/2>0$, $a=\sqrt{6sd}$ on the [real normal family](line_six.md#real-normal-backgrounds). Let $R>0$ be the large area scale. Vary $\det M=t/R$, so $V=9t^2/R^2$. Use $u=\sqrt{6s}\,t/(2d)$ for the argument of the [matrix profile](planar-rank.md) $A(2u)$, and put $v=u^2$. For the rank-one 5D interaction $J/e$, instead keep real $e\ne0$ fixed and use
$$
 a=|e|/2,\qquad \epsilon_1=t/R,\qquad u=it/4,\qquad v=-t^2/16 .
$$
The Gaussian width below uses this fixed $a$ also at nonzero $\epsilon_1$.

## Two choices of incoming packets

Take real two-component momenta $p,q$ with $x=[p,q]=p_wq_z-p_zq_w$. With $b=a/(2\sqrt3)$, the [critical cubic width](wave-packets.md#exact-gaussian-thresholds-at-zero-determinant), set
$$
 h_R(p)=\exp\!\left(-b|p|^2-\frac{|p|^4}{4R^2}\right),\qquad
 T_R(p)=\frac{3|p|^4}{4R^2},\qquad
 f_R(p)=h_R(p)D(T_R(p)).
$$
Use the first two packets with radial factor $D$ and the third with no extra factor. The measured symbol is
$$
 I_D(R,t)=\int_{\mathbb R^2\times\mathbb R^2}
           x F(x)\, f_R(p) f_R(q) h_R(-p-q)\,d^2p\,d^2q .        \tag{1}
$$
Here $F$ is the multiplier at the specified parameters, including $F=J/e$ in the second case. The area $x$ is the classical bracket. Swapping $p,q$ shows (1) is also twice the cubic evaluated on $p_w f_R(p)$, $q_z f_R(q)$ and $h_R(-p-q)$. Three radial packets without the momentum factor would integrate the odd symbol to zero.

Let $P_D(v)$ denote the limit of $I_D(R,t)/I_D(R,0)$ as $R\to\infty$. Take
$$
 D_0(T)=\sqrt T,\qquad D_1(T)=T(1-T/6).
$$
The latter packet has one nonzero radial node. With $L_j=(-4)^j[z^{2j}]A(z)$, $L_1=1/10$, the limiting tests give
$$
 \boxed{\begin{aligned}
 P_{D_0}(v)&=1-2L_1v+6L_2v^2-24L_3v^3\pmod{v^4},\\
 P_{D_1}(v)&=1-2L_1v+6L_2v^2-30L_3v^3\pmod{v^4},\\
 P_{D_1}(v)&=P_{D_0}(v)+\frac{v^3}{24}P_{D_0}'''(v).
 \end{aligned}}                                               \tag{2}
$$
The last identity is entire. In particular in the real 5D parameters the first difference is
$$
 [t^6]\log\frac{P_{D_1}(-t^2/16)}{P_{D_0}(-t^2/16)}
 =\frac{6L_3}{4096},\qquad
 70938670 < 10^{15}\frac{6L_3}{4096}<120653145 .
$$
This measures the full six-loop response including insertions. Neither lower coefficient is needed to extract it from the ratio.

## Which signs come from bare contacts?

Take the logarithm of the second test at $v=0$. Its fourth- and sixth-order coefficients in $u$ are
$$
 \begin{aligned}
 [v^2]\log P_{D_1}&=6L_2-\frac1{50},\\
 [v^3]\log P_{D_1}&=\frac65L_2-\frac1{375}-30L_3.
 \end{aligned}                                                 \tag{3}
$$
In the [soft decomposition](edge-four.md#the-bulk-soft-integral) $E_{2r}(1)$ is the bare contact with $2r$ geometric loops. Define $K$ to be the contribution to $L_3$ from lower geometric orders, so that
$$
 \begin{aligned}
 2L_2 &= L_1 E_2(S_2)-4E_4(1),\qquad E_2(S_2)=181/4290,\\
 3K&=L_2E_2(S_4)+L_1^2 E_2(S_{22})-4L_1 E_4(S_2),\\
 L_3&=K+\frac{16}{3}E_6(1).
 \end{aligned}
$$
Here $S_m$ is the sum of $m$th powers of nonsoft local areas and $S_{22}$ the sum of products of squared areas over distinct unordered pairs. Use [the exact four-loop value](edge-four.md#two-and-four-loops) $L_2=383723/1701000-130727\pi^2/5806080$ and the [six-loop enclosure](edge-six.md). In each row omit **only** the bare contact at the indicated order, keeping all lower vertices, including the full $L_2$ in the six-loop test. The strict intervals below enclose the coefficient of the logarithm multiplied by $10^{12}$.

| Power | Omitted contact | Lower contacts alone | Full result |
|---|---|---:|---:|
| $v^2$ | $E_4(1)$ | $-10^{12}\cdot21/2860$ | $(203716234,203716235)$ |
| $v^3$ | $E_6(1)$ | $(52402605,52402606)$ | $(-1096899816,-78747393)$ |

Thus both signs reverse. In 5D the substitution $v=-t^2/16$ makes the full coefficients at $t^4$ and $t^6$ **both positive**, while each lower-contact value is negative. This is a decomposition of a calculated response, without assuming the truncated graphs define a separate consistent theory. The bare six-loop contribution can also be recovered by
$$
 E_6(1)=\frac3{16}\left(
 -\frac16[v^3]\log\frac{P_{D_1}}{P_{D_0}}-K\right).
$$
The strict sign is determined without an exact value for the remaining six-loop period.

## The critical scaling limit

For radial factors of polynomial growth continuous on $[0,\infty)$, one has locally uniformly in complex $t$,
$$
 \boxed{\displaystyle
 \lim_{R\to\infty}\frac{I_D(R,t)}{R^2}
 =\frac{\pi^2}{a^2}\int_0^\infty
                e^{-T}D(T)^2 A(2u\sqrt T)\,dT.}              \tag{4}
$$
Thus the unperturbed limits for $D_0,D_1$ in units of $\pi^2/a^2$ are $1,2/3$. All packets in (1) are integrable against the absolute cubic series for finite $R$ by [the four-wave estimate](wave-packets.md).

By reflection the two signs of $x$ contribute equally. On $x>0$ complete the square with the rotation $B$ through $120$ degrees,
$$
 B=\frac12\begin{pmatrix}-1&-\sqrt3\\\sqrt3&-1\end{pmatrix},
 \qquad
 b(|p|^2+|q|^2+|p+q|^2)-a[p,q]=2b|q-Bp|^2 .
$$
Set $p=\sqrt R\,U$, $q=Bp+Y$. The measure is $R\,d^2U\,d^2Y$. At fixed $U\ne0,Y$ the three momenta divided by $\sqrt R$ approach equal lengths with successive angles $120$ degrees. Write $T=3|U|^4/4$. Then
$$
 \frac{x}{R}\longrightarrow\sqrt T,\qquad
 T_R(p),T_R(q)\longrightarrow T,\qquad
 \frac{|p|^4+|q|^4+|p+q|^4}{4R^2}\longrightarrow T.
$$
The [analytic limit](analytic-profile.md) gives $e^{-ax}F(x)\to A(2u\sqrt T)/(2a)$, since the scaled parameter there is $tx/R$. In 5D the limit is $A(it\sqrt T/2)/(2a)$.

For domination use the [crossing bound](crossing-volume.md) in the [shifted series](analytic-profile.md#taking-the-limits). At fixed $j$ sum the factorial $(2k+1-2j)!$ first. On compact $t$ sets, $|V|\le C/R^2$ and $d$ stays separated from zero for large $R$. In 5D use $s=1$, $d=(e^2+t^2/R^2)/24$ and $V=-e^4t^2/(1536R^2)$. In either case $|\sqrt{6sd}|\le a+C/R^2$, giving on $x>0$
$$
 e^{-ax}|F(x)|\le
 C e^{Cx/R^2}\sum_{\substack{j\ge0\\\mathrm{loop\ orders}}}
 \frac{(C x^2/R^2)^j(1+\log(2j+2))^{Cj}}{(j!)^2}
 \le C_\eta e^{\eta x^2/R^2}
 \qquad(\eta>0).
$$
The last inequality uses $C^j(1+\log(2j+2))^{Cj}/j!\le C_\delta\delta^j$ for every $\delta>0$. Take $\eta=1/4$. Since $2x^2\le |p|^4+|q|^4$, a polynomial in $|U|,|Y|$ times $\exp(-|U|^4/8-2b|Y|^2)$ dominates the scaled integrand. Integrating out $Y$ gives $\pi/(2b)$ and radial integration gives $d^2U=\pi\,dT/\sqrt{3T}$. Including reflection and $x/R$ gives (4). This argument justifies Taylor extraction at every fixed order by Cauchy's formula. It does not take the interactions at fixed nonzero $V$ through an unregulated Gaussian limit.

## Selecting any even loop order

For the first packet the measure in (4) is $T e^{-T}dT$. Its $j$th moment is $(j+1)!$. For the second the normalized moment is
$$
 \frac32\int_0^\infty e^{-T}T^{j+2}(1-T/6)^2\,dT
 =(j+1)!\left(1+\frac14\binom j3\right).
$$
This gives (2). Even matching the first moment determines the node within $D(T)=T(h-T)$, since
$$
 \int_0^\infty e^{-T}(T-2)T^2(h-T)^2\,dT=2(h-6)^2 .
$$

More generally let $L_m^{(1)}(T)$ be the associated Laguerre polynomial, distinct from the response coefficients $L_j$. For $m\ge1$ use Rodrigues' identity
$$
 T e^{-T} L_m^{(1)}(T)=\frac1{m!}
       \frac{d^m}{dT^m}\big(e^{-T}T^{m+1}\big).
$$
Integrating by parts $m$ times gives moments $(-1)^m\binom jm(j+1)!$. In (1) one can use different radial factors on $p$ and $q$ while retaining the area weight. Taking $\sqrt T$ and $(-1)^m\sqrt T\,L_m^{(1)}(T)$ and dividing by the unperturbed first test gives exactly
$$
 \frac{v^m}{m!}\frac{d^m}{dv^m}P_{D_0}(v)
   =(-1)^m (m+1)! L_m v^m\pmod{v^{m+1}} .
$$
Every lower loop response cancels. This concerns the scaling limit, with each coefficient evaluated in the full reduced theory.

For two identical radial factors instead choose
$$
 D(T)^2=T\big(1+c(-1)^m L_m^{(1)}(T)\big).
$$
Small positive $c$ is allowed since the signed polynomial has positive leading coefficient. The response equals $P_{D_0}+c v^m P_{D_0}^{(m)}/m!$. For $m=3$ the largest possible $c$ is $1/4$, since $L_3^{(1)}(0)=4$ and $1-L_3^{(1)}(T)/4=(3/2)T(1-T/6)^2$. The two sign reversals in (3) persist for every $1/5\le c\le1/4$, by affine dependence and the [rational endpoint checks](packet_probe.log). In particular $c=1/5$ permits a strictly positive radial factor for $T>0$ with no radial sign change.

The [replay](packet_probe.py) checks the critical square and Jacobian factors, Laguerre moments through $m=32$, the unique node, both strict sign changes and the 5D coefficients. It uses the exact theta and four-loop [moments](edge_moments.log) and the signed [six-loop bounds](edge_six.log).

~~~sh
python3 -IB packet_probe.py | cmp - packet_probe.log
~~~
