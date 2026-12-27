# Wilson intervals reverse the relative spacing of high Moyal zeros

At fixed $\sigma_2=4a^2\ne0$ use $r=\sigma_3^2/\sigma_2^3$ from [triality](triality.md). The plane-wave multiplier at $r=0$ is $\sinh(ax)/a$ for area $x$. Let $x_n$ be the zero starting at $i\pi n/a$ for a positive integer $n$. Write $\delta_n=[r]\,x_n(r)/x_n(0)$ as in the [bulk calculation](resonance.md), with $[r]$ extracting the linear coefficient. Use $\delta_n^{\rm line}$ for the same test on the [symmetric length-one M2 commutator](line-moments.md). Only a first-order zero is needed on the line. By the [ordered Wilson identity](interval_all.md), the contribution of the intervals is $\delta_n-\delta_n^{\rm line}$.

For either multiplier the first correction to $n x_{n+1}/((n+1)x_n)$ is the difference of consecutive fractional shifts. A common rescaling of all momenta drops out, including the change from fixed $\sigma_2$ to fixed [bare Moyal parameter](resonance.md). The two results are
$$
 \boxed{\begin{aligned}
 \delta_{n+1}^{\rm line}-\delta_n^{\rm line}&>0\qquad(n\ge1),&
 \lim_{n\to\infty}\frac{n^2}{\log n}
   (\delta_{n+1}^{\rm line}-\delta_n^{\rm line})&=\frac14,\\
 \lim_{n\to\infty}n^{3/2}(\delta_{n+1}-\delta_n)&=-\frac{3}{32},&
 \lim_{n\to\infty}n^{3/2}
 \big[(\delta_{n+1}-\delta_{n+1}^{\rm line})
      -(\delta_n-\delta_n^{\rm line})\big]&=-\frac{3}{32}.
 \end{aligned}}                                                    \tag{1}
$$
Thus the sign of the relative spacing response at every sufficiently high harmonic is determined by the ordered intervals. At the first two harmonics both spacings increase. These statements concern the first variation at $r=0$. No convergence of the full symmetric line projection at fixed nonzero $r$ is assumed.

The fractional shifts themselves satisfy
$$
\begin{array}{c|ccc}
  &\text{symmetric line}&\text{ordered intervals}&\text{bulk}\\ \hline
 \displaystyle\lim_{n\to\infty}\delta_n &7/24&1/12&3/8\\
 \displaystyle\sum_{\substack{n\ge1\\\mathrm{harmonics}}}
                 \delta_n/(\pi n)^2 &1/144&1/180&1/80
\end{array}
$$
Here each column uses its indicated contribution. The interval fraction at high zeros is $2/9$, half its value $4/9$ in the [large positive area coefficient](large-degree.md). The fractions refer to fixed $\sigma_2$.

## A transform of the two Yangian triangles

Put $x=it/a$. In the line multiplier times $a/i$, the coefficient of $r$ is
$$
 G(t)=\sum_{\substack{k\ge1\\\mathrm{area\ orders}}}
     \frac{(-1)^k\,4^k(2k+1)!\,B_{k-3}}{(2k+1)!} t^{2k+1},
 \qquad \delta_n^{\rm line}=\frac{(-1)^{n+1}}{\pi n}G(\pi n).
$$
Here $B_{k-3}$ is the [line coefficient](line-moments.md) at $\sigma_2^{k-3}\sigma_3^2$. In its difference formula (2), $h_k$ sums the first $k$ odd reciprocals. Integrating by parts gives
$$
 \int_0^1 x^{2k-1}\operatorname{arctanh}x\,dx
 =\frac{h_k}{2k}.
$$
Indeed choose the primitive $(x^{2k}-1)/(2k)$. Therefore
$$
 \frac{h_k}{2k}+\frac{h_k-1}{2(k+1)}
 =\int_0^1 x^{2k}\big((x^{-1}+x)\operatorname{arctanh}x-1\big)\,dx .
$$
The other two terms in the difference sum to $k(k-1)/18-k/2$. On $\sin t$ apply this polynomial at $k=(t\partial_t-1)/2$. Its value at $t=\pi n$ is $-7\pi n(-1)^n/24$. Summing the geometric powers under the integral gives
$$
 \delta_n^{\rm line}=\frac7{24}-\frac1{\pi n}
 \int_0^1 \frac{(1+x^2)\operatorname{arctanh}x-x}{1-x^2}
                \sin\big(\pi n(1-x)\big)\,dx .                     \tag{2}
$$
The summed sine difference before specialization is $\sin t-\sin(xt)/x$, vanishing at $x=1$. Absolute convergence follows from the factorial and the bound $2k^2$ on the scaled coefficients, immediate from $h_k\le k$.

For the table sum (2) with weight $1/(\pi n)^2$. The sine series with denominator $(\pi n)^3$ equals $x(1-x^2)/12$. Termwise integration follows from $|\sin(\pi n(1-x))|\le\pi n(1-x)$. Thus
$$
 \frac7{144}-\frac1{12}\left(\frac12+\frac13-\frac13\right)=\frac1{144}.
$$
The [bulk sum](zero-sums.md#independent-check-from-the-two-loop-graphs) supplies the remaining column.

## A single sign change

The factor multiplying the sine in (2) is
$$
 \begin{aligned}
 \int_0^1\frac{1+z^2}{1-z^2}
       \left(\frac{x}{1-x^2}-\frac{x}{1-z^2x^2}\right)dz
 &=\int_0^\infty \sinh(sx)e^{-s} f(s)\,ds,\\
 f(s)&=\int_0^1\frac{1+z^2}{1-z^2}
              \big(1-z^{-2}e^{-s(1/z-1)}\big)\,dz .
 \end{aligned}
$$
The first equality uses the elementary Laplace integrals of $\sinh(sx)$. In $f$ put $v=1/z-1$. The integrand becomes
$$
 \left(1+\frac1v-\frac1{v+2}\right)
                 \big((1+v)^{-2}-e^{-sv}\big).
$$
Its absolute integral is bounded by a constant times $1+s^{-1}+|\log s|$ by splitting at $v=1$ and using $\min(sv,1)$ on the smaller interval. Together with the sine bound at $x=1$ and $\sinh(sx)\le s e^s$ for $0<s<1$, this justifies both integrations. At $t=\pi n$ the integral of $\sinh(sx)\sin(t(1-x))$ over $0<x<1$ is $t\sinh(s)/(s^2+t^2)$. Thus
$$
 \frac7{24}-\delta_n^{\rm line}
 =\int_0^\infty \frac{W(s)}{s^2+\pi^2n^2}\,ds,\qquad
 W(s)=\tfrac12(1-e^{-2s})f(s).
$$
The function $f$ is strictly increasing. With $\gamma$ Euler's constant,
$$
 f(s)=\log(2s)+\gamma-1-\frac1s+
                       \int_0^\infty\frac{e^{-sv}}{v+2}\,dv .
$$
This follows by integrating $(1-e^{-sv})/v-1/(v+2)$ up to a common cutoff. Hence $W$ changes sign once, from negative to positive. It is bounded near zero and $W(s)-(\log(2s)+\gamma-1)/2$ is bounded by a constant times $1/s$ for $s\ge1$.

For $m>n$ divide $\delta_m^{\rm line}-\delta_n^{\rm line}$ by $\pi^2(m^2-n^2)$. Its kernel against $W$ is
$$
 \frac{1}{(s^2+\pi^2n^2)(s^2+\pi^2m^2)} .
$$
The [rational bounds](line_spacing.log) give
$$
 -5148086501814849<10^{18}\delta_1^{\rm line}<-5148086501814848,
 \qquad
 47195727191426091<10^{18}\delta_2^{\rm line}<47195727191426092 .
$$
They use the first 68 terms with the $2k^2$ bound on the tail and alternating Machin bounds on $\pi$. The integral is therefore positive for $(n,m)=(1,2)$. The ratio of any displayed kernel to this first kernel is nondecreasing in $s$. Replacing that ratio by its value at the sign change gives a strictly positive lower bound. This proves strict ordering for all harmonics.

Dominated convergence gives the limit $7/24$. With $m=n+1$, substitute $s=\pi n v$ in the difference. For fixed $v>0$, $W(\pi n v)/\log n$ tends to $1/2$, bounded for $n\ge2$ by a constant times $1+\log(1+v)$. The first limit in (1) follows from $\int_0^\infty(1+v^2)^{-2}dv=\pi/4$.

## Consecutive bulk harmonics

The [bulk shift integral](resonance.md#the-two-loop-source-as-a-measure) has kernel
$$
 \frac{d}{dy}\frac{\sin(2\pi n y)}{8\pi n y(1-y)} .
$$
A difference of its known large-$n$ leading terms alone does not control an adjacent spacing. We strengthen the endpoint and interior estimates separately.

**Endpoints.** Use the [folded density](resonance.md#the-high-harmonics)
$\rho(y)=-7/5-3\sqrt y/2+R(y)$ and a smooth cutoff at zero. For $0<\eta<1/2$ the remainder obeys, on $u<y<2u$ near zero,
$$
 |R(y)|\le C_\eta u^{1-\eta},\qquad
 |R'(y)|+\operatorname{Var}_{[u,2u]}R'\le C_\eta u^{-\eta} .
$$
Here $\operatorname{Var}$ denotes total variation. For the regular rows this is precisely the [second derivative bound on a shell](resonance.md#regularity-of-the-other-terms), using a cutoff equal to one on the shell. For the [five factored rows](resonance.md#the-exceptional-terms) with $y=hS$, the exceptional choice $S=b$ gives a finite sum of powers as there. Otherwise the derivative before averaging is $\mathbf1_{S>y}P'(y/S)/S^2$, since $P(1)=0$. Its variation is bounded by a constant times the sum of absolute polynomial coefficients times $\mathbf1_{S>u}/S^2$. The given $S^{-2+\eta}$ moments suffice.

For row 8 at $c<1/2$ subtract the displayed leading integrand $P(0,0,T)$. The error and its $T$ derivative are bounded by a constant times $c+y$. All partial derivatives through order two in $y$ are bounded. Split at $c=y$. Differentiation twice gives an absolute bound by a constant times
$$
 1+y^{-1/2}+\int_y^{1/2} c^{-3/2}\,dc
$$
from the moving upper limit $T=y/c$, including the contribution at $c=y$. The subtracted integral has just a square root and integer powers near zero by integrating each monomial in $T$. For $c\ge1/2$ integrate in $T$ first. Two derivatives at the moving limit $p=y/(1-c)$ cost at most $(1-c)^{-2}$, canceled by the factor $(1-c)^2$ of the density. This proves the variation estimate.

Integrate the kernel by parts. The atom and constant make no change to leading order in the difference. The square root gives $3/(16\sqrt n)$ by the [sine integral](resonance.md#evaluating-the-endpoint-transform). Its smooth cutoff error away from zero decays faster than $n^{-2}$ by integration by parts. The correction from $1/(1-y)-1$ after integration by parts can be included in the remainder estimate below since it multiplies $y^{-1/2}$ by a function vanishing at zero.

In the remainder integral the difference of the two factors $1/n$ costs at most $C_\eta n^{-2+\eta}$ by the existing absolute estimate. Differencing the phases supplies $e^{2\pi i y}-1$. After canceling the denominator $y$, the remaining Fourier integral is bounded on each shell by
$$
 C_\eta u^{-\eta}\min(u,1/n).
$$
The second bound uses one integration by parts against a function of bounded variation. Summing over dyadic shells and restoring $1/n$ gives $C_\eta n^{-2+\eta}$ again.

**Interior.** With a smooth cutoff away from zero and one, each of the [fourteen phases](resonance.md#the-fourteen-phases) contributes at most $C/n^2$. Indeed use two integrations by parts along a face whenever there is a nonzero tangential derivative. The conductance singularities lie on untouched boundary coordinates. At a stationary point all entries with positive conductance must agree at an interior value, by varying their weights.

* In rows $0,1,5,6,9$ vary $h$ unless $h=1$. There the remaining entries use constants or $1-v$. In rows $2,3,4,8$ transfer mass from $1-h-z$ to a positive one of $h,z$ if possible. When $h+z=1$, vary $z$ along that edge if an active entry depends on it. The only possible cancellation left is row 4 with $h=1,z=0,v=1/2,a=c=1/2$. Its derivatives in $1-h-z,z$ are $-1/4,1/4$.
* Rows 11 and 13 have an active affine tail. In row 12 the $u$ derivatives have one sign and the $z$ derivatives the other. The only stationary possibility is $u=1,z=0,v=1/2,a=c=1/2$. Its derivatives in $u,z$ are $1/4,-1/4$.
* In row 10 with two active entries the same boundary calculation applies up to cyclic permutation. With three, $u,v,z$ are interior. Equality of the three entries makes them a cycle of the increasing map $x\mapsto1-y/x$, hence equal. Stationarity then gives $u=v=z=1/2$, $a=b=c=1/3$. In coordinates $(u,v,z,a,b)$ the Hessian determinant is $-9/8$. Stationary phase in five variables gives a bound $C n^{-5/2}$.

At each exceptional corner the two stated normal derivatives stay nonzero in a neighborhood. Integrate once in each of those two ordinary tail coordinates, retaining the boundary terms. This gives $C/n^2$ there as well.

Consequently the bulk difference minus
$3((n+1)^{-1/2}-n^{-1/2})/16$ has absolute value at most $C_\eta n^{-2+\eta}$. This proves (1). The [replay](line_spacing.py) checks the exceptional derivatives, the Hessian, the line coefficients against the direct triangles, the first eight shifts and twelve inverse moments.

~~~sh
python3 -IB line_moments.py | cmp - line_moments.log
python3 -IB resonance.py | cmp - resonance.log
python3 -IB line_spacing.py | cmp - line_spacing.log
~~~
