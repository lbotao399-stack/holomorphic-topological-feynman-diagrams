# The finite gauge threshold at the square and hexagonal tori

Take $T,U$ at $\mathrm i$ or $\rho=e^{2\pi\mathrm i/3}$. In the [one-loop threshold](threshold.md#absolute-thresholds), subtract only the term $b_i I$ with $b_i=6k_i-60$ fixed by the [K3 spectrum](compact.md#the-massless-term-from-the-wheels). The remaining answer is independent of the wall. At enhanced symmetry take the continuous limit of the gauge threshold.

| $(T,U)$ | $\Delta_i-b_i I$ |
|---|---|
| $(\mathrm i,\rho)$ or $(\rho,\mathrm i)$ | $-2\log 1728-4\sqrt3\log(2+\sqrt3)$ |
| $(\mathrm i,\mathrm i)$ | $-4\log 432$ |
| $(\rho,\rho)$ | $-6\log 48$ |

In particular for $k_i=10$ these are the entire gauge thresholds. The remaining wall has $k_j=14$ and receives $24 I$ in addition. This gives a smooth example in which a vanishing one-loop beta coefficient leaves a finite string correction.

## Which Green function

In [Zhou, (1.1.1)](https://arxiv.org/pdf/1312.6352#page=2), the weight-four Green function $G_2$ is $-2$ times the sum over $PSL_2(\mathbb Z)$ of the Legendre function
$$
 Q_1(r)=\frac r2\log\frac{r+1}{r-1}-1,\qquad
 r=1+\frac{|T-\gamma U|^2}{2T_2\operatorname{Im}(\gamma U)}.
$$
Each projective matrix lifts to two opposite charges. The [unfolded integrand](threshold.md#unfolding-the-common-term) is $2Q_1(r)$ for **each**. Consequently
$$
 \mathcal I=-2G_2(T,U),\qquad
 \Delta_i-b_i I=G_2(T,U)-2\log|j(T)-j(U)|.
$$
The value [Zhou, (2.2.22)](https://arxiv.org/pdf/1312.6352#page=22) is $G_2(\rho+1,\mathrm i)=-12\log(2+\sqrt3)/\sqrt3$. Translation invariance and $j(\rho)=0$, $j(\mathrm i)=1728$ give the first entry. The corresponding gravitational answer from (3) is
$$
 \Delta_{\rm grav}(\mathrm i,\rho)=528 I-40\log1728-96\sqrt3\log(2+\sqrt3).
$$

## Cancellation at equal moduli

For $U=\mathrm i,\rho$ let $e=2,3$ respectively be the order of the projective stabilizer. The evaluated Green constants [Zhou, Theorem 1.2.2(a), (1.2.17), (1.2.21)](https://arxiv.org/pdf/1312.6352#page=6) are
$$
 \lim_{T\to U}\Big(G_2(T,U)-2e\log(2\pi|T-U|)\Big)
 -\frac e3\log|\Delta(U)|=
 \begin{cases}
 -4\log6& U=\mathrm i,\\
 -3\log12& U=\rho .
 \end{cases}
$$
Here $\Delta=\eta^{24}$ is the modular discriminant. Use $DE_4=(E_2E_4-E_6)/3$, $DE_6=(E_2E_6-E_4^2)/2$ with $D=(2\pi\mathrm i)^{-1}\partial_T$. At $\mathrm i$, $E_6=0$ and $E_4^3=1728\Delta$. At $\rho$, $E_4=0$ and $E_6^2=-1728\Delta$. The leading absolute coefficients are therefore
$$
 \begin{aligned}
 \lim_{T\to\mathrm i}\frac{|j(T)-1728|}{|T-\mathrm i|^2}
 &=1728\pi^2(1728|\Delta(\mathrm i)|)^{1/3},\\
 \lim_{T\to\rho}\frac{|j(T)|}{|T-\rho|^3}
 &=\left(\frac{2\pi}{3}\right)^3 1728(1728|\Delta(\rho)|)^{1/2}.
 \end{aligned}
$$
Subtracting twice the logarithm cancels both the singularities and the discriminants. The two finite values reduce to
$$
 \begin{aligned}
 4\log 2-4\log6-\tfrac83\log1728&=-4\log432,\\
 6\log3-3\log12-3\log1728&=-6\log48 .
 \end{aligned}
$$
The gravitational threshold retains its logarithmic divergence. These formulas use the generic massless subtraction throughout.

## Independent charge check

The [replay](elliptic.py) enumerates all matrices of determinant one through $r=16384$. For an integer bottom row $(c,d)$ with coprime entries, the top rows differ by $(kc,kd)$ for integer $k$. Since $|T|=|U|=1$, both row norms $|cU+d|^2$ and $|aU+b|^2$ are bounded by $2r U_2/T_2\le 3r$. The first follows by comparing imaginary parts and the second by inverting both points. Hence the enumeration is finite with a quadratic inequality in $k$.

For equal arguments omit the $2e$ massless terms. In the limit $T\to U$ each removed charge contributes
$\log(4U_2^2)-2-2\log|T-U|$ up to a function tending to zero. Thus if $C$ is the evaluated Green constant above, the target sum of the remaining charges is
$$
 4e(1-\log(4\pi U_2))-\frac{2e}3\log|\Delta(U)|-2C .
$$

For distinct images of either elliptic point the hyperbolic cosine of their distance is at least $3/2$, by the integer formulas in [the enumeration](elliptic.py). Disks of radius $\log(3/2)$ are disjoint since $\cosh(2\log(3/2))=97/72<3/2$. Each such disk has area $2\pi/12$. All disks with $r\le R$ lie in a disk of area at most $2\pi\cdot3R/2$. Counting at most six lifts per image gives at most $108R$ charges. The summand is at most $2/(3(r^2-1))$ by its convergent logarithm series. Integrating the counting bound against $2/r^3$ gives
$$
 0<\sum_{\substack{\gamma\in SL_2(\mathbb Z),\ r>R\\\mathrm{charges}}}2Q_1(r)
 \le\frac{144R}{R^2-1}<\frac1{100}\quad(R=16384).
$$
The [interval checks](elliptic.log) use Arb to test all three exact values against the corresponding finite sum and this remainder. They independently distinguish the two sign lifts from a single projective copy.
