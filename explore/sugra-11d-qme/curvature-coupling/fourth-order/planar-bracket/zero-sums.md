# The commuting momenta determine the triality parameters

For exponential planar Hamiltonians the [binary vector output](README.md) at nonzero area $x=[p,q]$ vanishes exactly at a zero of $F(x)$. Count one member $x_*$ of each opposite nonzero pair, with its order of vanishing. Put
$$
 S_l=\sum_{\substack{x_*\\\mathrm{opposite\ zero\ pairs}}}x_*^{-2l},\qquad l\ge1.
$$
For the [normalized rank-one cubic](triality.md) $F=J/e$ one obtains
$$
 \boxed{\begin{aligned}
 S_1&=-\frac{\sigma_2}{24},&
 S_2&=\frac{\sigma_2^2}{1440},&
 S_3&=-\frac{\sigma_2^3}{60480}
       -\frac{323\,\sigma_3^2}{345945600}.
 \end{aligned}}                                               \tag{1}
$$
In particular these areas with their multiplicities determine the three line parameters up to permutation and simultaneous sign. Recover $\sigma_2,\sigma_3^2$ from $S_1,S_3$, choose either sign of $\sigma_3$, and take the three roots of $u^3-\sigma_2u-\sigma_3=0$. In the normal background this determines the spectrum of the traceless $M$ up to the same ambiguity for known $s=\lambda g\ne0$, since $\sigma_2=24sd$, $\sigma_3^2=-1536s^3V$, $d=-\operatorname{tr}M^2/2$ and $V=9(\det M)^2$. Jordan data are invisible in the reduced cubic.

If the unit of area is free and $\sigma_2\ne0$ then
$$
 \frac{S_2}{S_1^2}=\frac25,\qquad
 \frac{S_3}{S_1^3}=\frac8{35}+\frac{323}{25025}\,
                 \frac{\sigma_3^2}{\sigma_2^3}.
$$
The second ratio measures the [strict isomorphism invariant](symmetry.md) for invertible $M$. When $\sigma_2=0$ use (1) directly. These tests refer to the binary output, for which the master equation includes higher contacts.

Indeed $F(x)/x$ is entire in $x^2$ of order [at most $3/5$](area-concentration.md), with value one at zero. Hadamard factorization gives absolute convergence and
$$
 \frac{F(x)}x=\prod_{\substack{x_*\\\mathrm{opposite\ zero\ pairs}}}
       \left(1-\frac{x^2}{x_*^2}\right),\qquad
 S_l=-l[x^{2l}]\log\frac{F(x)}x .
$$
Substitution of the [three low coefficients](triality.md#the-two-parameters-from-diagrams) gives (1), with no small-coupling assumption.

## Which zeros supply the loop correction?

Fix $\sigma_2\ne0$. Put $a^2=\sigma_2/4$, $w=ax$,
$r=\sigma_3^2/\sigma_2^3=-V/(9d^3)$ and $\Phi_r(w)=aF(w/a)$. At $r=0$ one has $\Phi_0=\sinh$. For $n\ge1$ let $w_n(r)$ continue the simple zero $i\pi n$ at zero coupling ratio. Only a germ for each $n$ is needed. With $A$ the [planar matrix cubic after removing its common phase](planar-rank.md), let $\zeta$ run over its opposite zero pairs, with multiplicities. For every $j\ge1$,
$$
 \boxed{\displaystyle
 \sum_{\substack{n\ge1\\\mathrm{Moyal\ harmonics}}}
             [r^j]w_n(r)^{-2j}
   =j(-1)^j[z^{2j}]\log A(z)
   =(-1)^{j+1}\sum_{\substack{\zeta\\\mathrm{profile\ zero\ pairs}}}
                    \zeta^{-2j}.}                             \tag{2}
$$
Here $[r^j]$ extracts a Taylor coefficient at zero. The profile product follows from [exponential growth in $z$](../../../../five-d-cs-costello/order-six/planar/triangle/entire.md). With $A(2t)=1-t^2/10+L_2t^4-L_3t^6$ through degree six, the first three sums in (2) are

| Order in the loop parameter | Tracked inverse moment | Exact value |
|---|---|---|
| Two | square | $1/40$ |
| Four | fourth power | $L_2/8-1/1600$ |
| Six | sixth power | $3(L_3-L_2/10+1/3000)/64$ |

The [four-loop value](edge-four.md) uses $L_2=383723/1701000-130727\pi^2/5806080$. The last entry is strictly between $211088415169325/10^{20}$ and $370174730966618/10^{20}$ by the [six-loop bound](edge-six.md). These loop orders include all lower-vertex insertions at the specified degree.

In contrast, the sum over **all** zero pairs of $\Phi_r$ has zero coefficient at the corresponding power $r^j$ for each of these moments, and for every higher diagonal moment. In fact
$$
 H_j(w)=[r^j]\log\frac{\Phi_r(w)}{\sinh w}
 \quad\text{vanishes through degree }6j-1\text{ at }w=0
$$
by the [monomial rule](all-orders.md). Thus the complete coefficient is $-j[w^{2j}]H_j=0$. For example the complete inverse-square sum equals $-1/6$ for all $r$, yet the shifts of the finite Moyal zeros alone give $1/40$ at first order. The [large-momentum zeros](escaping.md) account for this difference.

## Contour calculation

For $l\ge j\ge1$ a more general equality is
$$
 \sum_{\substack{n\ge1\\\mathrm{Moyal\ harmonics}}}[r^j]w_n(r)^{-2l}
 =\mathbf1_{l=j}\,j(-1)^j[z^{2j}]\log A(z)-l[w^{2l}]H_j(w).       \tag{3}
$$
In particular the sum vanishes for $j<l<3j$.

On $|w|=\pi(N+1/2)$ the modulus of $\sinh w$ is at least a fixed positive multiple of $\exp(|\operatorname{Re}w|)$. This follows from $|\sinh w|^2=\sinh^2(\operatorname{Re}w)+\sin^2(\operatorname{Im}w)$ and the distance from $i\pi\mathbb Z$. With $r=-z^2/w^2$ the [complex limit](complex-profile.md) gives
$$
 \frac{\Phi_{-z^2/w^2}(w)}{\sinh w}\ \longrightarrow\ A(z)
$$
uniformly on those circles and on compact sets in $z$. On a sufficiently small fixed $z$ disk take the logarithm vanishing at zero. Cauchy extraction gives $w^{-2j}H_j(w)\to(-1)^j[z^{2j}]\log A(z)$ uniformly on the circles.

The function $H_j$ is meromorphic in $w$ by expanding the logarithm at $r=0$. Integrate $w^{-2l}H_j'(w)$ divided by $2\pi i$ on the circle. Around a simple Moyal zero, applying the argument principle first on a small circle and then extracting $[r^j]$ gives $[r^j]w_n(r)^{-2l}$. The opposite zero gives the same residue. The origin contributes $2l[w^{2l}]H_j$. Integration by parts on the large circle replaces the integrand by $2l w^{-2l-1}H_j(w)$. Its limiting integral gives (3) after dividing by two. This uses no common disk of analyticity for the moving zeros.

The sums converge absolutely. On $|w-i\pi n|=1$ use the [fixed-order power bound](complex-profile.md#a-power-bound-at-each-fixed-order) through order $j$ in the polynomial expansion of $H_j$. There
$$
 H_j(w)=(-1)^j w^{2j}[z^{2j}]\log A(z)
           +O_j(n^{2j-\alpha}),\qquad \alpha>0.
$$
After the same integration by parts the leading term integrates to zero on this small circle, since it encloses no origin. The remaining term is bounded by a constant times $n^{2j-2l-1-\alpha}$.

## Independent check from the two-loop graphs

For the [relative shifts](resonance.md#the-two-loop-source-as-a-measure) $\delta_n=w_n'(0)/(i\pi n)$ take the signed theta measure $\mu$ there. Its mass is zero and its endpoint mass is $1/10$. With
$$
 K_n(y)=\frac{d}{dy}\frac{\sin(2\pi n y)}{8\pi n y(1-y)},\qquad
 \delta_n=\int_0^1 K_n(y)\,d\mu(y),
$$
put $u=\min(y,1-y)$. Taylor expansion for $nu\le1$ gives $|K_n|\le C(1+n^2u)$, and the elementary bound for $nu>1$ is $C/u$. Thus $\sum_{n\ge1}|K_n|/n^2$ is uniformly bounded. The Fourier series
$$
 \sum_{\substack{n\ge1\\\mathrm{harmonics}}}
   \frac{\sin(2\pi n y)}{n^3}
 =\frac{2\pi^3}3 y(y-1/2)(y-1)
$$
gives $\sum_{n\ge1}K_n(y)/n^2=-\pi^2/12$ in the interior. At either endpoint the value is $\pi^2/24$, since $K_n=1/4$. Therefore
$$
 \sum_{\substack{n\ge1\\\mathrm{harmonics}}}\frac{\delta_n}{n^2}
 =\frac1{10}\left(\frac{\pi^2}{24}+\frac{\pi^2}{12}\right)
 =\frac{\pi^2}{80}.
$$
This proves (2) for $j=1$ independently of the profile limit.

For $l\ge2$ the kernel series is uniformly convergent up to the endpoints, since $|K_n|\le C(1+n)$. The sine series of the Bernoulli polynomial $B_{2l+1}$ gives
$$
 \sum_{\substack{n\ge1\\\mathrm{harmonics}}}\frac{\delta_n}{(\pi n)^{2l}}
 =\frac{(-1)^{l+1}2^{2l-3}}{(2l+1)!}
 \int_0^1\frac{d}{dy}
 \left(\frac{B_{2l+1}(y)}{y(1-y)}\right)d\mu(y).
$$
The derivative is a polynomial of degree $l-1$ in $(1-2y)^2$. The first two moments vanish, and the fourth power of $1-2y$ integrates to $646/(5\cdot6435)$. In degree seven the leading coefficient of the derivative is $-5/16$. Hence
$$
 \sum_{\substack{n\ge1\\\mathrm{harmonics}}}\frac{\delta_n}{n^4}=0,\qquad
 \sum_{\substack{n\ge1\\\mathrm{harmonics}}}\frac{\delta_n}{n^6}
 =-\frac{323\pi^6}{32432400}.
$$
Already the first two sums force shifts of both signs. The [exact check](zero_sums.py) compares the Fourier calculation with division of the theta series by the Moyal series through $l=41$. The [log](zero_sums.log) also checks (1), the profile moments and the bounds on escaping zeros.

~~~sh
python3 -IB zero_sums.py | cmp - zero_sums.log
~~~
