# The reduced master equation on wave packets

For balanced complex planar momenta $p_i$, $0\le i\le3$, let $P=\max_{i<j}|[p_i,p_j]|$. Take the [full four-input equation](all-orders.md#the-scalar-equation). At order $k$ in the curvature coupling let $\mathcal B_k$ denote the sum of absolute contributions, **including** $|s|^k$, with absolute values before the graph sums, length integrals, and allocations of the powers of $d,V$ at the vertices. On compact sets of $s,d,V$ there are constants $C,B$ such that
$$
 \boxed{\displaystyle
 \mathcal B_k\le
 \frac{\big(CP(1+\log(2k+4))^B\big)^{2k+2}}{(2k+2)!}.}         \tag{1}
$$
The separate tree channels and loop contacts can therefore be integrated against momentum packets decaying as $\exp(-b|p|^\nu)$ for **any** $\nu>2$, $b>0$. The result is the analytic reduced master equation for such packets. At $\nu=2$ the answer already depends on $b$ in the Moyal sector. On the real momentum plane with $a=\sqrt{6sd}>0$, $V=0$, identical Gaussian widths $b$ suffice for the cubic if $b>a/(2\sqrt3)$, and for the separate four-input channels if $b>a/2$. Both inequalities are sharp for absolute convergence.

## From four real waves to complex area invariants

At $L=2r>0$ loops use the [bare density](reduction.md) $D_\Gamma$ in the projective length variables. For real $1/8\le x\le1/4$ and $1/3\le z\le1/2$ take
$$
 p_0=(-z,-x),\quad p_1=(1,0),\quad p_2=(0,1),\quad
 p_3=(z-1,x-1).
$$
All external pairs are independent and no nonempty proper subset sums to zero. The total positive source remains one in each scalar coordinate. The [crossing estimate](crossing-volume.md#the-area-spent-by-crossings) applies with extreme determinants $1,z-x$. The shear still gives two sources and two sinks. At unrestricted lengths the sum of all vertex and internal crossing costs is at most $1+z-x<2$. Use these costs without any exceptional vertex, $\epsilon=1$ and $J=r$ in the [graph count](crossing-volume.md#graph-count-times-volume). The exceptional drawing argument only uses nonzero subsums and nonparallel exterior rays. Thus, uniformly on the rectangle,
$$
 \sum_{\substack{\Gamma\\ L\text{-loop graphs}}}
 \frac{1}{|\operatorname{Aut}\Gamma|}\int |D_\Gamma(x,1,z)|
 \le \frac{(C_0(1+\log(L+2))^{B_0})^L}{L!}.                    \tag{2}
$$
This includes the factor $\pi^{L/2}$ of the Gaussian section bound.

At fixed lengths $D_\Gamma$ is a homogeneous polynomial of degree $L$ in $x=[01]$, $y=[12]$, $z=[20]$. Indeed the two holomorphic blocks are linear in the respective wave coordinates and mix by determinant-one row operations, with $L$ rows in each. The three determinants freely generate the invariants of three planar covectors. On $y=1$ expand in products $T_i(16x-3)T_j(12z-5)$ of Chebyshev polynomials, $i+j\le L$. The cosine coefficient formula gives (2) times four for the graph sum and absolute integral of each coefficient. The sum of absolute monomial coefficients in a product is at most $39^{i+j}$ by the three-term recurrence, since $2(16+3)+1=39$ and $2(12+5)+1=35$. There are at most $(L+1)^2$ products. Homogenizing every monomial in $y$ now gives, for arbitrary complex waves, (2) times $P^L$ with an enlarged constant $C_0$. This includes $y=0$. In particular the bound holds even for the absolute sum over kernel monomials weighted by the actual areas.

## Summation before integration on the waves

Write $\omega_v$ for each vertex area. The [joint tree average](edge-support.md#three-currents-and-one-tree-vertex) gives $\sum_v|\omega_v|\le2P$. At fixed $k,L$ the total vertex degree is $m=2k+2-L$. For any odd vertex degree $h\le 2k+1$ the [factorial estimate](crossing-volume.md#recovering-the-second-factorial) bounds the absolute coefficient including all background powers by
$$
 \frac{(C_1(1+\log(2k+4))^{B_1})^h}{h!}.
$$
The sum over the allowed vertex degrees is bounded by the sum over all nonnegative allocations of $m$, giving at most $(2P)^m/m!$ times the common numerator. Together with (2) and the heat factor, the remaining factorial sum is bounded by
$$
 \sum_{\substack{L+m=2k+2\\L,m\ge0}}\frac1{L!m!}
 =\frac{2^{2k+2}}{(2k+2)!}.
$$
The three tree channels use $L=0$ and the same vertex estimate. This proves (1). In particular for every $\eta>0$ the total is bounded by $C_\eta\exp(C_\eta P^{1+\eta})$. One may absorb the logarithmic powers in $(h!)^{\eta/(1+\eta)}$ at degree $h$ and use Hölder as in the [first convergence estimate](convergence.md#growth-and-the-full-four-wave-identity).

On the real momentum plane or its complexification take packets bounded by constants times $\exp(-b|p|^\nu)$, with Euclidean norm on the underlying real coordinates. Use ordinary Lebesgue measure in the independent momenta, eliminating the last by conservation. Since $2P\le\sum_i |p_i|^2$, take $0<2\eta<\nu-2$. The majorant times the packets is integrable with room for every polynomial in the momenta. Fubini therefore permits termwise integration, including over every loop order. The pointwise [reduced equation](all-orders.md) implies its integrated form. The same reasoning applies with lattice counting measure.

The binary convolution also closes on this class. For packets $f,g$ of common exponent $\nu>2$, take their smaller decay constant $b$. With outgoing momentum $k$, write
$$
 B(f,g)(k)=\int f(p)g(k-p) F([p,k-p])\,dp .
$$
The cubic bound absorbs at most half the decay up to a constant. Since $|p|^\nu+|k-p|^\nu\ge2^{1-\nu}|k|^\nu$, one more half gives a bound by a constant times $\exp(-2^{-1-\nu}b|k|^\nu)$ with an integrable factor in $p$ left over. These are momentum-space statements on the reduced interaction. They do not construct the unrestricted eleven-dimensional theory on compactly supported fields.

## Exact Gaussian thresholds at zero determinant

Now fix $V=0$, $a=\sqrt{6sd}>0$ and real two-component momenta, so $F([p,q])=\sinh(a[p,q])/a$. For $b,c>0$ put $Jk=(-k_2,k_1)$ for $k=(k_1,k_2)$ in this calculation. The two exponentials satisfy
$$
 \begin{aligned}
 -b|p|^2-c|k-p|^2\ \pm a[p,k]
 &=-(b+c)\left|p-\frac{ck\mp aJk/2}{b+c}\right|^2
   -\frac{bc-a^2/4}{b+c}|k|^2 .
 \end{aligned}                                                \tag{3}
$$
In particular let $D_{b,c}(k)$ be the integral of $\exp(-b|p|^2-c|k-p|^2)|F([p,k-p])|$ over $p$. The two exponentials exchange under reflection across the $k$ axis. Integrating their difference on the half-plane $[p,k]>0$ yields
$$
 \boxed{\displaystyle
 D_{b,c}(k)=
 \frac{\pi}{a(b+c)}
 \exp\!\left(-\frac{bc-a^2/4}{b+c}|k|^2\right)
 \operatorname{erf}\!\left(\frac{a|k|}{2\sqrt{b+c}}\right).}     \tag{4}
$$
Here $\operatorname{erf}(v)=2\int_0^v e^{-t^2}dt/\sqrt\pi$. Its limit at positive infinity is one. The multiplier is odd, so taking the absolute value **inside** this integral is essential.

For pure Gaussian envelopes the following absolute integrals converge exactly under the indicated conditions, with divergence also at equality.
$$
\begin{array}{c|c}
 \text{momentum integral} & \text{condition}\\ \hline
 \int D_{b,c}(k)\,dk & 4bc>a^2\\
 \int D_{b,c}(k)\exp(-h|k|^2)\,dk & 4(bc+bh+ch)>a^2\\
 \int D_{b,c}(k)D_{h,l}(-k)\,dk &
 \dfrac{bc-a^2/4}{b+c}+\dfrac{hl-a^2/4}{h+l}>0
\end{array}
$$
The second is the balanced cubic, and the third a single tree channel in the four-input equation. For $D=bc+bh+ch>a^2/4$ the middle integral equals
$$
 \int D_{b,c}(k)e^{-h|k|^2}\,dk
 =\frac{\pi^2}{2\sqrt D\,(D-a^2/4)} .
$$
Indeed integrate (4) in polar coordinates and integrate by parts on the error function. The boundary terms vanish because its value at zero is zero and the Gaussian decays at infinity. All widths are positive. The conditions give sufficient bounds for all packets with the corresponding envelopes. At a common width $a/(2\sqrt3)<b\le a/2$ the cubic is absolutely integrable while the separate tree channels fail this test, even though their pointwise Jacobi sum is zero. For $\nu<2$ each radial packet $\exp(-b|p|^\nu)$ dominates a positive constant times a Gaussian of arbitrarily small width. Thus the power $2$ cannot be reduced in a result uniform over all these backgrounds. No Gaussian sufficiency for general $V\ne0$ is assumed.

At the critical cubic width, adding a fourth-power damping to each external packet gives a [large-area probe](packet-probe.md) that separates the two-, four- and six-loop terms.

The [symbolic checks](wave_packets.py) verify the interpolation domain, the homogeneous bound and the independent Gaussian formulas in (3)–(4).

~~~sh
python3 -IB wave_packets.py | cmp - wave_packets.log
~~~
