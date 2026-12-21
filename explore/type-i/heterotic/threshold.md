# One-loop thresholds on K3 times a two-torus

Take the [two-wall index](compact.md) with $k_1+k_2=24$, no Wilson lines and an unbroken simple factor on each wall. The torus Kähler and complex structure parameters are $T,U$ in the upper half-plane. Use subscripts $1,2$ for real and imaginary parts of $T,U,\tau$, with $q=e^{2\pi\mathrm i\tau}$. For momentum and winding integers $m_1,m_2,n_1,n_2$ write
$$
 M^2=\frac{|TU n_2+T n_1-U m_1+m_2|^2}{T_2 U_2},\qquad
 \Theta_{\Gamma_{2,2}}=
 \sum_{\substack{m_1,m_2,n_1,n_2\in\mathbb Z\\\mathrm{momenta\ and\ windings}}}
 q^{m_1n_1+m_2n_2}e^{-\pi\tau_2 M^2}.
$$
These are the lattice conventions of [Cheng et al., (2.3)–(2.10), (4.3)](https://arxiv.org/pdf/1306.4981v2). At zero external curvature the new supersymmetric index is
$$
 Z_{\rm new}=2\mathrm i\,\Theta_{\Gamma_{2,2}} [W]_0
 =-2\mathrm i\,\Theta_{\Gamma_{2,2}}\frac{E_4E_6}{\Delta},
 \qquad \Delta=\eta^{24}.
$$
This identifies an index of short multiplets. The signed multiplicity is fixed by the massless wheels. The torus trace prescription is an additional physical input.

## The insertions

For the gauge current at wall $i$ take a Cartan generator $Q$ with $(Q,Q)=1/2$. The insertion in the trace is $Q^2-1/(8\pi\tau_2)$, with $Q^2$ acting by the squared charge. For gravity it is $\widehat E_2=E_2-3/(\pi\tau_2)$. Use the thresholds of [Henningson and Moore, (1.2)–(1.3)](https://arxiv.org/pdf/hep-th/9608145) with the generic massless subtraction $b$,
$$
 \Delta_i=\int_{\mathcal F}\frac{d^2\tau}{\tau_2}
       \left(\Theta_{\Gamma_{2,2}}G_i-b_i\right),\qquad
 \Delta_{\rm grav}=\int_{\mathcal F}\frac{d^2\tau}{\tau_2}
       \left(\Theta_{\Gamma_{2,2}}G_{\rm grav}-b_{\rm grav}\right).
$$
Here $\mathcal F$ is the standard modular fundamental domain. Cut it at fixed height before taking the limit. Work first away from massless enhancements.

In $W$ set $X_i=tQ$ with all other arguments zero. From [the quadratic term](compact.md#completing-the-index) at $N=0$,
$$
 \begin{aligned}
 [t^2]W&=\frac{E_6^2-E_2E_4E_6}{48\Delta}+\frac32 k_i,\\
 G_i&=2\left(2[t^2]W-\frac{[W]_0}{8\pi\tau_2}\right)
     =\frac{E_6^2-\widehat E_2 E_4E_6}{12\Delta}+6k_i,\\
 G_{\rm grav}&=2\widehat E_2[W]_0=-2\widehat E_2\frac{E_4E_6}{\Delta}.
 \end{aligned}                                                     \tag{1}
$$
Their constant Fourier terms at infinite height give
$$
 b_i=6k_i-60,\qquad b_{\rm grav}=528.
$$
For $E_7$, $\operatorname{tr}_{56}Q^2=6$ and $\operatorname{Tr}_{133}Q^2=18$. The massless fields give $2(6(k_i-4)/2-18)=6k_i-60$. On the trivial $E_8$ wall the vector gives $-2\cdot30=-60$. For gravity the six-dimensional difference $244$ of hypermultiplet and vector multiplicities loses three from the four-dimensional $S,T,U$ vectors, giving $46+2(244-3)=528$. At $(k_1,k_2)=(24,0)$ the two integrands agree with [Angelantonj, Florakis and Pioline, (4.6)](https://arxiv.org/pdf/1203.0566v4#page=31).

## Absolute thresholds

Use $j=E_4^3/\Delta=q^{-1}+744+196884q+\cdots$ and Euler's constant $\gamma_E$. The constant and simple-pole integrals in this subtraction are
$$
 \begin{aligned}
 I&=\int_{\mathcal F}\frac{d^2\tau}{\tau_2}
       (\Theta_{\Gamma_{2,2}}-1)
 =-\log\left(\frac{8\pi e^{1-\gamma_E}}{3\sqrt3}
          T_2U_2|\eta(T)\eta(U)|^4\right),\\
 \int_{\mathcal F}\frac{d^2\tau}{\tau_2}
       \Theta_{\Gamma_{2,2}}(j-744)
 &=-4\log|j(T)-j(U)|.
 \end{aligned}
$$
The first uses [Angelantonj, Florakis and Pioline, (3.37)](https://arxiv.org/pdf/1110.5318v2), where $\Gamma_{2,2}=\tau_2\Theta_{\Gamma_{2,2}}$. In the second use $c(-1)=1,c(0)=0$ in [Harvey and Moore, (A.30)–(A.32)](https://arxiv.org/pdf/hep-th/9510182). This is the product with leading coefficient one in the chamber $T_2>U_2$ and its continuation.

There is a single remaining integral. It is the absolutely convergent charge sum
$$
 \mathcal I=
 \sum_{\substack{m_1 n_1+m_2 n_2=1\\\mathrm{integer\ momenta\ and\ windings}}}
 \left[\left(1+\frac{M^2}2\right)\log\left(1+\frac4{M^2}\right)-2\right].
                                                               \tag{2}
$$
The two opposite charge vectors count separately. The individual answers are
$$
 \boxed{\begin{aligned}
 \Delta_i&=(6k_i-60)I-2\log|j(T)-j(U)|-\tfrac12\mathcal I,\\
 \Delta_{\rm grav}&=528I-40\log|j(T)-j(U)|-12\mathcal I .
 \end{aligned}}                                                  \tag{3}
$$
Thus a transfer of one instanton changes the two gauge thresholds by $+6I,-6I$ and leaves gravity invariant. In particular
$$
 \begin{aligned}
 \Delta_1-\Delta_2&=6(k_1-k_2)I,\\
 24\Delta_i-\Delta_{\rm grav}&=(144k_i-1968)I-8\log|j(T)-j(U)|.
 \end{aligned}                                                   \tag{4}
$$

## Unfolding the common term

Write $D=q\,d/dq$ on holomorphic Fourier series. Ramanujan's equations give
$$
 \begin{aligned}
 -6D\left(\frac{E_4 E_6}{\Delta}\right)
 &=E_2\frac{E_4 E_6}{\Delta}+5j-3456,\\
 \mathcal P&=-\left(D+\frac1{2\pi\tau_2}\right)\frac{E_4E_6}{\Delta}
 =\frac16\left(\widehat E_2\frac{E_4 E_6}{\Delta}+5j-3456\right).
 \end{aligned}
$$
Since $E_6^2/\Delta=j-1728$, the two insertions in (1) are
$$
 G_i=b_i+\tfrac12(j-744)-\tfrac12\mathcal P,\qquad
 G_{\rm grav}=528+10(j-744)-12\mathcal P.
$$
The integral of $\Theta_{\Gamma_{2,2}}\mathcal P$ with measure $d^2\tau/\tau_2$ gives (2). Here is a direct derivation with the seed normalized by its growing Fourier coefficient. This is the $s=2$ case of the [Niebur series calculation, §§3–4](https://arxiv.org/pdf/1203.0566v4).

Use $t=2\pi\tau_2$. The modular function $\mathcal P$ is the sum over the left cosets of the translation subgroup in $PSL_2(\mathbb Z)$ of the transforms of
$$
 e^{-2\pi\mathrm i\tau_1}h(t),\qquad
 h(t)=e^t(1-1/t)+e^{-t}(1+1/t).
$$
Indeed $t^2(h''-h)=2h$ and the Taylor series starts at $2t^2/3$. Absolute convergence on compacta follows by comparison with the Eisenstein sum at two. At the cusp the nonidentity contribution is bounded by a constant times $1/\tau_2$, by summing $\tau_2^2/|c\tau+d|^4$ first in $d$ for $c\ne0$. The positive-sign differential expression $\tau_2^2(\partial_{\tau_1}^2+\partial_{\tau_2}^2)$ has eigenvalue two on the sum. The same is true of $\mathcal P$ by differentiating its expression as a raised holomorphic form. Both have growing term $(1-1/t)q^{-1}$ and decay after its subtraction. Their difference vanishes by the maximum principle applied to its real and imaginary parts.

For the unfolding cut the modular domain at height $Y$. The images fill the strip up to the high cusp and its nontrivial translates. The latter omitted integral tends to zero, bounded by the nonidentity estimate integrated against the bounded theta sum with measure $d^2\tau/\tau_2$ at height above $Y$. On the strip, integration in $\tau_1$ enforces $m_1n_1+m_2n_2=1$. With $r=1+M^2/2>1$, each term becomes
$$
 \int_0^\infty \frac{dt}{t}\,e^{-rt} h(t)
 =2\int_0^\infty e^{-rt}\frac{d}{dt}\frac{\sinh t}{t}\,dt
 =r\log\frac{r+1}{r-1}-2.
$$
To justify the lower end of the strip one may first restrict $\tau_2$ to a compact interval. The full theta sum in absolute value is bounded by a constant times $\tau_2^{-2}$ near zero, so the oscillatory phase requires care. For fixed $Y$ retain the deleted translates before extending the strip. Their total absolute contribution is integrable by the preceding estimate. The integral on the retained set is absolutely convergent by the compact-domain Poincaré bound. This justifies the strip calculation for finite $Y$. After the Fourier projection the summands are positive and the upper limit can be taken monotonically.

For convergence and the geometry of the enhancement, put
$$
 \gamma=\begin{pmatrix}m_1&-m_2\\ n_2&n_1\end{pmatrix}\in SL_2(\mathbb Z).
$$
Then $M^2=|T-\gamma U|^2/(T_2\operatorname{Im}\gamma U)$ and $r$ is the hyperbolic cosine of the distance from $T$ to $\gamma U$. The summand has convergent expansion
$$
 r\log\frac{r+1}{r-1}-2=
 \sum_{\substack{\ell\ge1\\\mathrm{logarithm\ series}}}
 \frac{2}{(2\ell+1)r^{2\ell}} .
$$
Distinct images of a fixed $U$ have a positive separation, and the stabilizer is finite. Disjoint disks of half the separation centered at points with $r\le R$ fit in a disk of area bounded by a constant times $R$ by the hyperbolic area formula $2\pi(\cosh d-1)$ at radius $d$. Thus the series converges absolutely off the enhancement divisor.

## Direct cusp test

For a single root with $m_1n_1+m_2n_2=1$ only $q^{-1}$ can produce a nonanalytic term at $M^2=0$. In (1) the two polar coefficients are
$$
 [q^{-1}]G_i=\frac1{4\pi\tau_2},\qquad
 [q^{-1}]G_{\rm grav}=-2+\frac6{\pi\tau_2}.
$$
In the cusp above height $Y>1$, the integrals of $e^{-\pi\tau_2 M^2}$ against $d\tau_2/\tau_2$ and $d\tau_2/(\pi\tau_2^2)$ have nonanalytic terms $-\log M^2$ and $M^2\log M^2$, respectively. The second follows from the first by integration by parts. Modulo real analytic functions the two threshold contributions per root are therefore
$$
 \frac14M^2\log M^2,\qquad (2+6M^2)\log M^2 .
$$
Their combination in (4) is $-2\log M^2$. At $T=U$ a root satisfies $n_2U^2+(n_1-m_1)U+m_2=0$. For generic $U$ there are two. At $U=\mathrm i$ the norm condition is $m_1^2+n_2^2=1$, giving four. At $U=\rho=e^{2\pi\mathrm i/3}$ it is $m_1^2+m_1n_2+n_2^2=1$, giving six. Consequently at fixed $U$ the coefficients of $\log|T-U|$ in (4) are $-8,-16,-24$, in agreement with the branching orders $1,2,3$ of $j$. The separate gauge threshold is finite there.

The [elliptic values](elliptic.md) give the finite gauge thresholds at both enhancements and the separate gravitational result at distinct elliptic points.

[Exact replay](threshold.py) · [Output](threshold.log). The replay derives the insertions from the external Hessians on all 19 smooth charge assignments. It checks the modular differential identity through $q^{12}$, the seed, the radial equation and the three sets of massless charges.
