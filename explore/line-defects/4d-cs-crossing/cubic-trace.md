# Two cubic vertices between straight Wilson lines

**Continuation and scope.** The full-trace calculation below remains unchanged. The later [individual exchange](angular-exchanges.md) and [individual bulk](individual-bulk/README.md) calculations retain all matrix coefficients and complete every ordinary cubic topology. They show that determinant fusion and the ordinary crossing have equal full traces but differ by $z^{-3}(N^2/36+N^2/(12\pi^2)+1/6)(P-I/N)$ at order $\hbar^3$. Thus the trace agreement below does not identify the two matrices; the [fusion note](fusion.md) has been qualified accordingly.

We evaluate the order-$\hbar^3$ coefficient of the trace over both defining $\mathfrak{sl}_N$ lines. The Wilson couplings, trace pairing, geometric separation $z=z_1-z_2$ and angle $0<\theta<\pi$ are those of the [original crossing](README.md). Write $H(\theta)/z^3$ for the integral of the graph with two cubic vertices joined by a propagator, each vertex attached once to each straight line. This number precedes its symmetry factor and color. The closed expression is

$$
H(\theta)=\frac1\pi\left[
\frac{\cos\theta}{\sin^3\theta}
 \left(\theta(\pi-\theta)-\sin^2\theta
       -2(\pi/2-\theta)\sin\theta\cos\theta\right)
-(\pi/2-\theta)\right].
$$

## The bulk integral

Use the counterclockwise unit normal $n_i$ to line $i$. Write $(X,u)$ and $(Y,v)$ for the two integration points in $\mathbb R^2\times\mathbb C$. The normal coordinates at the first point are $p_i=n_i\cdot X$, the displacements are $d_i=n_i\cdot(X-Y)$, and $w=u-v$. Integrating the tangent of line $i$ gives the bulk one-form of CWY (5.4),

$$
\frac{2(\bar u-\bar z_i)\,dp_i-p_i\,d\bar u}
 {4(p_i^2+|u-z_i|^2)^{3/2}} .
$$

The two vertex factors are $(\mathrm i/2\pi)\,du$ and $(\mathrm i/2\pi)\,dv$ times their structure tensors. In the frame $(p_1,p_2,\bar u)$ the two external forms annihilate the column $T_U=(p_1/[2(\bar u-\bar z_1)],p_2/[2(\bar u-\bar z_2)],1)^{\mathsf T}$. At the second point use $T_V$ with $p_i-d_i,v$. The original component propagator (4.4) between the columns is the determinant with columns $(d_1,d_2,2\bar w)^{\mathsf T},T_U,T_V$, divided by $2\pi\sin\theta(|X-Y|^2+|w|^2)^2$. Multiplication by the external numerators factors this determinant. With $F_i=(\bar u-\bar z_i)d_i-\bar w p_i$, the result in real measures is

$$
\frac{H(\theta)}{z^3}=
-\frac{\bar z}{64\pi^3}\int
 \frac{F_1F_2\,dp_1\,dp_2\,d^2(X-Y)\,d^2u\,d^2v}
 {(|X-Y|^2+|w|^2)^2
  \displaystyle\prod_{i=1}^{2}
  (p_i^2+|u-z_i|^2)^{3/2}((p_i-d_i)^2+|v-z_i|^2)^{3/2}} .
$$

Here $d^2u=(\mathrm i/2)du\wedge d\bar u$. Changing the normals at $V$ to $X-Y$ contributes $\sin\theta$ and cancels the denominator from the propagator frame. Use compact positive Schwinger cutoffs on each original propagator before Gaussian integration. A line tangent integral changes the Schwinger weight from $t$ to a constant times $\sqrt t$ on the same interval. Every Gaussian below is then integrable. [Component propagator and cubic vertex, CWY I (4.4), (5.1)–(5.4)](https://arxiv.org/abs/1709.09993)

For the two propagators ending on line 1 use Schwinger parameters $A\lambda,A(1-\lambda)$ and for line 2 use $B\mu,B(1-\mu)$. Write $f=\lambda(1-\lambda)$, $g=\mu(1-\mu)$ and let $k$ be the central Schwinger parameter. The independent Gaussians in $p_1,p_2$ replace $F_i$ by $d_i(\bar v+\lambda\bar w-\bar z_1)$ and $d_i(\bar v+\mu\bar w-\bar z_2)$ for $i=1,2$, respectively. Their joint mass is $\pi/\sqrt{AB}$. On the relative real plane the quadratic form is $G=kI+Af\,n_1n_1^{\mathsf T}+Bg\,n_2n_2^{\mathsf T}$. Thus, with $C=k+Af+Bg$,

$$
\det G=kC+ABfg\sin^2\theta,\qquad
\int d_1d_2 e^{-(X-Y)^{\mathsf T}G(X-Y)}d^2(X-Y)
 =\frac{\pi k\cos\theta}{2(\det G)^{3/2}} .
$$

Set $h=AB/(A+B)$ and $D=C+h(\lambda-\mu)^2$. Integrating $v$ leaves the exponent $-C|w|^2-h|(\lambda-\mu)w-z|^2$. The two barred spectral numerators have zero centered holomorphic pair contraction. Completing the $w$ square gives their combined spectral integral

$$
-\frac{\pi^2 AB\,\bar z^2 C^2}{(A+B)^3D^3}
 \exp\!\left(-\frac{|z|^2 h C}{D}\right).
$$

The four external factors $1/\Gamma(3/2)$, the two line-variable Jacobians and the central weight $k\,dk$ give

$$
\frac{H(\theta)}{z^3}
 =\frac{\bar z^3\cos\theta}{8\pi}\int
 \frac{(AB)^{5/2}\sqrt{fg}\ k^2 C^2}
 {(A+B)^3(\det G)^{3/2}D^3}
 e^{-|z|^2 h C/D}\,dA\,dB\,dk\,d\lambda\,d\mu .
$$

This last integrand has constant phase. Write $A=rx$, $B=r(1-x)$, $k=r\kappa$, and $a=xf+(1-x)g$. The scale integral of $r^2e^{-br}$ is $2/b^3$ for $b>0$, canceling $D^3$. The remaining integral is

$$
H(\theta)=\frac{\cos\theta}{4\pi}\int_0^1 d\lambda\int_0^1 d\mu
\int_0^1\frac{\sqrt{fg}\,dx}{\sqrt{x(1-x)}}
\int_0^\infty
\frac{\kappa^2\,d\kappa}
 {(\kappa+a)[\kappa(\kappa+a)+x(1-x)fg\sin^2\theta]^{3/2}} .
$$

Put $\kappa=a t$ and $\tan(\phi/2)=\sqrt{xf/[(1-x)g]}$. Then $\sqrt{fg}\,dx/[a\sqrt{x(1-x)}]=d\phi$ and $x(1-x)fg/a^2=\sin^2\phi/4$. Both line parameters now integrate to one. With $v=t/(1+t)$, $s=\sin\theta$ and $J(k)$ defined by the inner integral,

$$
H(\theta)=\frac{\cos\theta}{4\pi}\int_0^\pi J(s\sin\phi)\,d\phi,\qquad
J(k)=\int_0^1\frac{v^2\,dv}{[v+(k^2/4)(1-v)^2]^{3/2}} .
$$

The bound $0\le J(k)\le2/3$ proves finiteness and justifies removing the Schwinger cutoffs by monotone exhaustion after the Gaussian contractions. It also gives $H(0^+)=1/6$, $H(\pi/2)=0$ and $H(\pi^-)=-1/6$ by dominated convergence and reflection. For $0<\theta<\pi/2$ the original graph is strictly nonzero.

Integration of the quadratic radical, followed by $y=\tan(\phi/2)$ in the angular average, gives

$$
J(k)=\frac{8[\log(1+k)-k+k^2/2]}{k^3}-\frac2{1+k}
 =8\int_0^1\frac{t^2\,dt}{1+kt}-\frac2{1+k},
\qquad
\int_0^\pi\frac{d\phi}{1+b\sin\phi}
 =\frac{2\arccos b}{\sqrt{1-b^2}} .
$$

At $k=0$ and $b=1$ use the continuous values. Write $\delta=\arccos s$. Substituting $x=\cos y$ gives

$$
\int_0^s\frac{x^2\arccos x}{\sqrt{1-x^2}}dx
 =\frac{\pi^2}{16}-\frac{\delta^2}{4}
 -\frac{\delta s\sqrt{1-s^2}}{2}-\frac{s^2}{4}.
$$

Inserting this primitive into the angular average gives the stated $H(\theta)$.

## The six exchange orderings

Multiplying each exchange by $z$ gives an independent point of the radial density $|z|^2/[\pi(|X|^2+|z|^2)^2]$. The two endpoint rankings are the rankings of projections onto axes separated by $\theta$. Let $p(\theta)$ be the probability that their relative permutation is odd for three points. Ordering the first line contributes $1/3!$.

As the axis turns through $\pi$, its three pairwise ties cut the circle of directions modulo $\pi$ into gaps equal to the three interior angles of the sampled triangle. An independent initial direction is uniform by rotation invariance. Hence the probability $p_0(\theta)$ of no inversions is $3\,\mathbb E[(\beta-\theta)_+]/\pi$, where $\beta$ is the angle at the first point and the subscript $+$ takes the positive part. The probability of three inversions is $p_0(\pi-\theta)$, and each of the three pairs inverts with probability $\theta/\pi$. Solving the equations for the four inversion counts gives

$$
p(\theta)=2-\frac{3\theta}{\pi}-2[p_0(\theta)-p_0(\pi-\theta)] .
$$

To compute this probability directly, rescale the radial law to $|z|=1$. Its exact mixture is $\int_0^\infty e^{-t}(t/\pi)e^{-t|X|^2}dt$. Conditional on the three independent exponential parameters, the two displacement vectors from the first point are centered isotropic Gaussians. After scaling each displacement to unit component variance their component correlation is $\rho=\sqrt{t_2t_3/[(t_1+t_2)(t_1+t_3)]}$. For the conditional angle density $f_\beta$ put $h=\rho\cos\theta$. The difference between the two supplements extends the two positive radial integrals to a whole-plane moment,

$$
f_\beta(\theta)-f_\beta(\pi-\theta)=
\frac{1}{2\pi(1-\rho^2)}\int_{\mathbb R^2}
 r t\exp\!\left[-\frac{r^2+t^2-2hrt}{2(1-\rho^2)}\right]dr\,dt
 =\frac{(1-\rho^2)\rho\cos\theta}{(1-\rho^2\cos^2\theta)^{3/2}} .
$$

The normalized Schwinger shares have density 2 on their unit simplex. Put $t_1/(t_1+t_2+t_3)=x$ and $t_2/(t_2+t_3)=(1-\cos\phi)/2$. For $0<\theta<\pi/2$ the expectation of the last fraction becomes $-2\cos\theta\,D'(s)/s$, where

$$
D(s)=\int_0^\pi d\phi\int_0^1
 \frac{x\,dx}{\sqrt{x+(s^2\sin^2\phi/4)(1-x)^2}} .
$$

Indeed the simplex density times $(1-\rho^2)\rho/(1-\rho^2\cos^2\theta)^{3/2}$ is
$\sin^2\phi\,x(1-x)^2\,dx\,d\phi/[2(x+(s^2\sin^2\phi/4)(1-x)^2)^{3/2}]$. Differentiation on compact subintervals of $0<s<1$ is integrable, also following from the bounded rational representation below. These integrals use only the three exchange propagators.

For $k=s\sin\phi$ the inner integral defining $D$ equals $\int_0^1(2-4t^2)/(1+kt)\,dt$ by integration of the quadratic radical. Thus

$$
D(s)=\frac4s\int_0^s\frac{\arccos x}{\sqrt{1-x^2}}dx
      -\frac8{s^3}\int_0^s\frac{x^2\arccos x}{\sqrt{1-x^2}}dx ,
\qquad
\int_0^s\frac{\arccos x}{\sqrt{1-x^2}}dx=\frac{\pi^2/4-\delta^2}{2}.
$$

Twice differentiating the inversion-count formula, then inserting these elementary primitives, gives

$$
p''(\theta)=\frac{12}{\pi\sin\theta}\frac{d}{d\theta}D(\sin\theta)
 =6H''(\theta),\qquad
p(\theta)=6H(\theta)-1+\frac{3\theta}{\pi}.
$$

The integration constants use $p(0)=0$, $p'(0^+)=3/\pi$ from the gap formula, and $H'(0^+)=0$ from the bulk primitive. Reversing one ranking gives $p(\pi-\theta)=1-p(\theta)$, extending the calculation to all transverse angles.

## Color and assembly

Write $\operatorname{Tr}$ for the trace over $V\otimes V$ and $c=P-I/N$. For even relative permutations the double-trace color is $\operatorname{Tr}(c^3)=-2(N^2-1)/N$ by cyclicity on both lines. An odd ordering exchanges two adjacent generators. The matrix-unit identity for the [two orders](README.md#color-and-an-all-order-check) gives an increment $N\operatorname{Tr}(c^2)=N(N^2-1)$. The symmetry factor of the bulk graph is $1/2$, from exchanging its two vertices after taking both traces. The two cyclic orders at each trace agree. For the trace pairing, $\operatorname{tr}_{\rm ad}(XY)=2N\operatorname{tr}_V(XY)$ on traceless matrices. Contracting the alternating bracket tensors in the same order gives $-2N(N^2-1)$ before the symmetry factor.

At order three, the number of endpoints plus the number of cubic vertices is six. Each traced line needs at least two endpoints. Five endpoints force a same-line pair at the lone cubic vertex and its external one-forms wedge to zero. With four endpoints every graph besides the two-vertex graph above contains a tadpole, a double bulk edge or a same-line pair at a vertex or propagator. Their exterior or color zeros hold with the Schwinger cutoffs. Vacuum components cancel. With six endpoints only the three exchanges survive. Combining the two independently integrated terms gives

$$
\begin{aligned}
z^3[\hbar^3]\operatorname{Tr}R
&=\frac{\operatorname{Tr}(c^3)}6+
 N(N^2-1)\left(\frac{p(\theta)}6-H(\theta)\right)\\
&=-\frac{N^2-1}{3N}
 +N(N^2-1)\left(\frac{\theta}{2\pi}-\frac16\right).
\end{aligned}
$$

At $N=3$ and $\theta=\pi/3$ this trace is $-8/9$. Both the exchange and two-vertex terms contain a nonzero contribution involving $H(\pi/3)$, and these contributions cancel. The right-angle value is $(N^2-1)(N^2-4)/(12N)$. The [determinant calculation](fusion.md) gives both channels of the conditional quantum crossing and recovers this trace at every angle. The ordinary matrix is now given independently by the [complete original-graph assembly](individual-bulk/remaining_topologies.md).

~~~sh
python3 explore/line-defects/4d-cs-crossing/cubic_trace.py
~~~
