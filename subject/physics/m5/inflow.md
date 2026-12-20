# M5 inflow and the flat eleven-dimensional obstruction

Independent derivation by Codex m5_inflow, 2026-12-20. Reviewed input `364a1c7f6c31288565a3665d40e14755088fb902`. All identities below are for local anomaly polynomials in rational characteristic classes.

## Coupling

Multiply the physical curvature term by $\xi$, with $\xi=1$ in [Haupt–Lukas–Stelle (2.2), (2.9)–(2.11), (2.15), (3.3)–(3.5)](https://arxiv.org/abs/0810.2685v2). The three-form is $C$, the M2 tension $T_3$. The positive real roots give
$$
 \beta^3=\frac{\kappa_{11}^4}{256\pi^{10}},\quad
 T_3=\frac{1}{2\pi\sqrt\beta},\quad
 T_3^3=\frac{2\pi^2}{\kappa_{11}^2},\quad
 \frac{(2\pi)^2}{2\kappa_{11}^2 T_3^3}
 =\frac{(2\pi)^4\beta}{2\kappa_{11}^2 T_3}=1.
$$
Use [the calibration](../../../explore/sugra-11d-qme/curvature-coupling/walker/calibration.md) for the common conversion $C=a\gamma$, volume, metric test and cubic test. Assume the tested coefficients are unchanged by other vertices in the transfer. With exponential $\exp(\sigma S_{11})$ and twisted exponential $\exp(I/\hbar)$,
$$
 g=-\frac{\sigma\hbar a^3}{2\kappa_{11}^2},\qquad
 \lambda=\frac{\sigma\hbar a\xi\beta}{2\kappa_{11}^2\,24},\qquad
 \frac{\lambda^3}{g\hbar^2}
 =-\frac{\sigma^2\xi^3}{14\,155\,776\pi^{10}} .
$$
The five graph values in [the flat obstruction](../../../explore/sugra-11d-qme/curvature-coupling/third-order/comparison.md) sum to $1008$ before the factor $-g/(4096\pi^{10})$. The mixed bracket gives $60480(-66560+96512)/520=3\,483\,648$. Their cancellation requires $-\sigma^2\xi^3=1$ on the stated zero one-loop branch. At $\sigma=i$ this fixes $\xi^3=1$. The flat graph alone leaves the cube-root ambiguity over $\mathbb C$.

## Linking sphere

Write $E_4=T_3\,dC/(2\pi)$ in M2 units away from sources. Use the conserved angular representative on the boundary, with no pullback four-form. In these units the preceding coefficients give the twelve-form of [Bah et al. (2.4)–(2.12)](https://arxiv.org/abs/1904.07250v1) at $\xi=1$,
$$
 I_{12}=-E_4^3/6-\xi E_4 X_8,\qquad
 X_8=\frac{p_1(T\oplus N)^2-4p_2(T\oplus N)}{192}.
$$
Here $T$ and $N$ are the physical tangent and normal bundles, $p_j$ the Pontryagin classes. For the sphere projection $\pi:S(N)\to W$ over the six-manifold $W$, write $e_4$ for the Euler class of the vertical tangent. The stable equality $T_\pi\oplus\mathbb R=\pi^*N$ gives $e_4^2=\pi^*p_2(N)$, while $\pi_*e_4=\chi(S^4)=2$. Charge $Q_5$ gives $E_4=Q_5e_4/2$. Hence
$$
 I_8^{\rm inflow}=\pi_* I_{12}
 =-\frac{Q_5^3}{24}p_2(N)-\xi Q_5 X_8.
$$
See [Freed–Harvey–Minasian–Moore (1.1), (3.2)](https://arxiv.org/abs/hep-th/9803205v1) and [Harvey–Minasian–Moore (2.2)–(2.6)](https://arxiv.org/abs/hep-th/9808060v1). The free tensor and fermions give independently by [Witten (5.1)–(5.5)](https://arxiv.org/abs/hep-th/9610234v1)
$$
 \begin{aligned}
 I_8^{\rm zm}(1)
 &=\left[\frac12\widehat A(T)\operatorname{ch}S(N)-\frac18 L(T)\right]_8\\
 &=\frac{p_2(N)-p_2(T)+(p_1(T)-p_1(N))^2/4}{48}\\
 &=X_8+\frac{p_2(N)}{24}.
 \end{aligned}
$$
Here $S$ denotes the spin bundle and $[\ ]_8$ retains form degree eight. The sum on one M5 is $(1-\xi)X_8$. Cancellation for general backgrounds fixes $\xi=1$. Requiring cancellation for charge $Q_5$ predicts the stack anomaly $I_8^{\rm zm}(Q_5)=-I_8^{\rm inflow}$ including the centre. The interacting $A_{Q_5-1}$ sector subtracts $I_8^{\rm zm}(1)$.

## Twisted free-field check

For a complex threefold $Z$ with a square root of its canonical bundle $K_Z$, now use $T=TZ$ holomorphic with Chern roots $x,y,t$ and Chern classes $c_j=c_j(T)$. Set $s=c_1=x+y+t$. The normal real bundle is $\mathbb R\oplus E_{\mathbb R}$, where $E=K_Z^{1/2}\otimes\mathbb C^2$ with residual $SL_2$ roots $\pm u$. Thus $E$ has roots $-s/2\pm u$ and $n=c_2(E)=s^2/4-u^2$. Multiplying total Chern classes gives
$$
 p_2(N)=n^2,\quad c_1(T\oplus E)=0,\quad
 c_4(T\oplus E)=c_2n-c_1c_3,\quad X_8=-\frac{c_2n-c_1c_3}{24}.
$$
Use $p_1=c_1^2-2c_2$ and $p_2=c_2^2-2c_1c_3+2c_4$ from the Chern roots, correcting the prose preceding Haupt–Lukas–Stelle (3.3). It follows that
$$
 \boxed{I_8^{\rm zm}(Q_5)=\frac{Q_5^3n^2-Q_5(c_2n-c_1c_3)}{24}.}
$$

The parity and degree shifts in [Raghavendran–Williams (2.21)–(2.22)](https://arxiv.org/abs/2210.07910v1) give $E-\Lambda^2T^*+K_Z$. Its half Dolbeault index agrees exactly,
$$
 I_8^{\rm zm}(1)=\left[\tfrac12\operatorname{Td}(T)
   (\operatorname{ch}E-\operatorname{ch}\Lambda^2T^*+\operatorname{ch}K_Z)\right]_8.
$$
Indeed $\operatorname{Td}(T)=e^{s/2}\widehat A(T)$ and $S(N)$ has weights $\pm s/2,\pm u$. Subtracting the twisted expression from the fermion term before the factor $1/2$ leaves
$$
 \widehat A(T)\left(e^{s/2}+e^{x-s/2}+e^{y-s/2}+e^{t-s/2}\right).
$$
Its even part in the roots equals $\widehat A(T)\operatorname{ch}S(T)/2=4L(T/2)$, where $T/2$ means evaluate the $L$ polynomial at halved roots. The degree-eight part is $L_8(T)/4$. Restoring $1/2$ reproduces precisely the tensor subtraction.

On pure $SL_2$, take $X$ with eigenvalues $\pm h$ and $u=ih/(2\pi)$. The self-paired doublet in [the benchmarks](../BENCHMARKS.md) and the heat kernel of [the heat convention](../NORMALIZATION.md) give
$$
 \mathcal S_3=\tfrac12\operatorname{Tr}_{\mathbf2} X^4=h^4,\qquad
 P^{\rm tw}_4=\frac{(-2\pi i)^{-3}(-1/6)\,3!\,\mathcal S_3}{4!}
 =2\pi i\,I_8^{\rm zm}(1)|_{SL_2}
 =-2\pi i\,I_8^{\rm inflow}(1)|_{SL_2}.
$$
The repository uses $I_{\rm phys}=-\mathcal S_3$ with negative descent sign. The worldvolume sign above is the positive convention. [inflow.py](inflow.py) tests the four-gon on pure $SL_2$. The [direct heat calculation](M5_HEAT.md) also tests the mixed, gravitational and odd terms.

## Chiral reduction

In [Raghavendran–Williams (3.16)–(3.17), (4.6)–(4.7)](https://arxiv.org/abs/2210.07910v1) select the linear odd section with factor $(z_1 dz_2-z_2 dz_1)/2$ and doublet weight $-u$. Coordinates have dual tangent weights. Including $K_Z^{-1/2}$, neutrality gives
$$
 -x-y+s/2-u=0,\quad
 \{-s/2+u,-s/2-u\}=\{-x-y,-t\},\quad
 n=t(x+y),\quad c_2n-c_1c_3=t^2\big((x+y)^2-xy\big).
$$
The transverse equivariant Euler class is $xy$. With $2c_1(F)=\pm t$ for the external $U(1)$ bundle $F$, [Alday–Benini–Tachikawa (2.8), (2.10)–(2.16)](https://arxiv.org/abs/0909.4776v1) gives
$$
 \frac{I_8^{\rm zm}(Q_5)}{xy}
 =\frac{c_R}{6}\frac{t^2}{4}+\frac{c_L-c_R}{24}t^2
 =\frac{t^2}{24}\left(Q_5+(Q_5^3-Q_5)\frac{(x+y)^2}{xy}\right).
$$
Thus $c_L$ including centre equals $Q_5$ at $y=-x$. For arbitrary $\xi$ the sign-reversed bulk polynomial instead gives $\xi Q_5$ there, a direct test of the curvature term. At $y=x$ the interacting value $4Q_5^3-3Q_5-1$ agrees with [Beem–Rastelli–van Rees (4.4)](https://arxiv.org/abs/1404.1079v2). For a compact spin surface use $\int c_2$ and $\int c_1^2$ in place of $1$ and $(x+y)^2/(xy)$. K3 yields $24Q_5$ and $\mathbb P^1\times\mathbb P^1$ yields $8Q_5^3-4Q_5$, including centre.

## Two tests of the quartic

Use the invariant basis $c_1^4,c_1^2c_2,c_2^2,c_1c_3,c_1^2n,c_2n,n^2$. Require divisibility by $t^2$ after the neutral restriction, meaning no order-zero or order-one terms in the transverse equivariant background. With $a=x+y,b=xy$ one has $(c_1,c_2,c_3,n)=(a+t,b+at,bt,at)$. At order zero $a^4,a^2b,b^2$ are independent, removing the first three coefficients. At order one the remaining columns are $ab,a^3,ab,0$, leaving exactly $n^2,c_2n-c_1c_3$. Their values after division by $t^2xy$ at equal and opposite weights are
$$
 \begin{pmatrix}4&3\\0&-1\end{pmatrix},\qquad \det=-4.
$$
Moreover the full neutral restriction has rank seven, as checked by exact coefficient extraction. The divisibility assumption is used only in this test. See the [independent classification of cocycles](ward/REVIEW.md).

Replay with `python3 -B inflow.py | cmp - inflow.log`. The script checks the numerical graph pairings from their rational summands, the flux units, the sphere integral by the two fixed poles, the two indices, the four-gon, the chiral specialization, the compact product and the exact matrix ranks. It takes the graph inputs and the physical descent law as given.
