# From the fivefold hexagons to heterotic Fourier coefficients

Use the two gauge choices in the [six-field heat calculation](../gravity/classification.md). In the same Cartan coordinates a difference of quartic gauge tensors fixes the difference of the two heterotic index series through degree six **at every Fourier level**. The constant term gives the [two exceptional walls](../../sugra-11d-qme/walls/) and the [orthogonal charge product](../gravity/charge.md). The [spinor test](spin.md) detects information at degrees eight and sixteen that the hexagons do not supply.

On [K3](compact.md) a single instanton transfer has a determinant of the two $E_7$ theta components as its complete gauge character. The seven [primitive traces](primitive.md) detect the two lattice cosets through degree eighteen. On [K3 times a two-torus](threshold.md) the same charge insertions give the individual gauge and gravitational thresholds, including the enhanced gauge loci. At the square and hexagonal tori the [finite gauge corrections](elliptic.md) reduce to logarithms.

## What is counted

Write $q=e^{2\pi i\tau}$ with $\operatorname{Im}\tau>0$. Take the even self-dual gauge lattices $\Lambda=E_8\oplus E_8$ and $\Lambda=D_{16}^+$ in Euclidean root coordinates. In rank $r=8,16$ let $D_r$ be the integer vectors of even coordinate sum and $D_r^+$ its union with the translate by $(1/2,\ldots,1/2)$. In rank eight $D_8^+=E_8$. The two cosets give an integral even lattice since the shift has norm squared $r/4$ and pairs integrally with $D_r$. The extension has index two in the sense $[D_r^+:D_r]=2$, canceling the covolume two of $D_r$.

Let $X$ be the gauge Cartan argument, $R$ the traceless fivefold tangent argument with roots $x_i$, and $R_{\rm real}$ the real tangent argument after complexification, with roots $\pm x_i$. Use
$$
 \Theta_\Lambda(\tau,X)=
 \sum_{\substack{w\in\Lambda\\\mathrm{lattice\ charges}}}
       q^{(w,w)/2} e^{(w,X)},\qquad
 \Delta=q\prod_{n\ge1}(1-q^n)^{24}.
$$
In the ten-dimensional chiral index the lattice and oscillator factors give
$$
 \begin{aligned}
 Z_\Lambda(\tau,X,R)&=\frac{\Theta_\Lambda(\tau,X)}{\Delta}
                      \prod_{i=1}^5 \Phi(x_i),\\
 \Phi(x)&=\frac{x}{2\sinh(x/2)}
       \prod_{n\ge1}\frac{(1-q^n)^2}{(1-e^x q^n)(1-e^{-x} q^n)}.
 \end{aligned}
$$
The product on $i$ runs over the five tangent roots. After multiplying out, the oscillators are fourteen neutral towers and five pairs with opposite tangent weights. This is the Witten genus factor times the heterotic gauge character with the physical transverse oscillators. We use the perturbative constant-term prescription of [Tachikawa–Yamashita, Physics Assumption 2.31 and Remark 2.32](https://arxiv.org/pdf/2108.13542#page=19), with the theta product in [their (D.8)](https://arxiv.org/pdf/2305.06196#page=71). The modular anomaly argument goes back to [Schellekens–Warner](https://doi.org/10.1016/0370-2693(86)90760-4). Positive Fourier coefficients here are weighted index moments. They do not count additional ten-dimensional chiral anomalies.

The norm-two vectors contribute $\operatorname{ch}_{\rm ad} X-16$ in both lattices. In $D_{16}^+$ the half-integral coset starts at norm four. The first oscillators supply $14+\operatorname{ch}R_{\rm real}$. Thus with $\widehat A(R)$ the product of the five factors $x_i/(2\sinh(x_i/2))$,
$$
           [q^0] Z_\Lambda
            =\widehat A(R)
                   (\operatorname{ch}_{\rm ad}X+\operatorname{ch}R_{\rm real}-2).
$$
Write $[\,\cdot\,]_j$ for homogeneous degree $j$ in $X,R$. The coefficient comparable to the reduced heat polynomial is $6![q^0][Z_\Lambda]_6/2$. The factor $6!$ polarizes and $1/2$ is the self-paired wheel divisor. In particular at $R=0$ this gives precisely half the sixth adjoint trace.

The agreement holds before choosing a gauge lattice. In the [heat calculation](../gravity/README.md#integrating-the-currents) the scalar directed cycles of even length $m$ contribute $-B_m/m!$, with $B_m$ the Bernoulli numbers. In the exponential generating series each connected cycle has a further $1/m$, giving $\log\widehat A$. The closed orientations give a constrained tangent trace, removing one scalar and supplying the even part of $\operatorname{tr}e^R$. At degree six this is $\operatorname{ch}R_{\rm real}/2-1$ times the scalar series. The open cycle contributes $\operatorname{ch}_{\rm ad}X/2$ times that series. This accounts separately for both terms in the constant coefficient.

## The four modular forms

Put $a=(X,X)$, $p=\operatorname{tr}R^2$, $u=\operatorname{tr}R^4$, $v=\operatorname{tr}R^6$ in the holomorphic tangent trace. In both lattices $a=C_2/60$, where $C_j$ denotes the $j$th adjoint trace. For the exceptional pair use $a=a_1+a_2$ in [the wall convention](../exceptional/README.md#order-two). In the orthogonal case $\operatorname{tr}X^2=2a$ in the defining trace. Define the coefficient $b_\Lambda$ by the fourth adjoint trace,
$$
 \begin{aligned}
 b_\Lambda&=\frac{C_4}{24}-\frac32a^2,\\
 b_{E_8\oplus E_8}&=-3a_1a_2,\qquad
 b_{D_{16}^+}=\operatorname{tr}X^4-a^2 .
 \end{aligned}
$$
These identities follow from the [exceptional moments](../exceptional/measure.md#two-mixed-experiments) and the [exterior-square trace](../gravity/README.md#integrating-the-currents).

Use the Eisenstein series $E_2,E_4,E_6$ with constant one and Fourier coefficients $-24\sigma_1(n),240\sigma_3(n),-504\sigma_5(n)$ respectively. Here $\sigma_k(n)$ sums the $k$th powers of the positive divisors of $n$. The modular completion is
$$
               \widehat Z_\Lambda=e^{-(a-p)E_2/24} Z_\Lambda .
$$
Indeed for a modular transformation with bottom row $(c,d)$ and $j=c\tau+d$, scale $X,R$ by $1/j$. Poisson summation on the self-dual lattice gives weight eight and exponential $\exp(ca/(4\pi i j))$. The theta denominator in $\Phi$ gives the inverse tangent exponential $\exp(-cp/(4\pi i j))$ after multiplication over the five roots. Since $E_2$ transforms to $j^2 E_2+6cj/(\pi i)$, the two exponentials cancel in the completion. Equivalently direct expansion gives
$$
 [\log\Phi(x)]_2=-\frac{x^2 E_2}{24},\quad
 [\log\Phi(x)]_4=\frac{x^4 E_4}{2880},\quad
 [\log\Phi(x)]_6=-\frac{x^6 E_6}{181440}.
$$

Multiplying $\widehat Z_\Lambda$ by $\Delta$ leaves holomorphic forms of weights $8,10,12,14$ respectively. The level-one ring $\mathbb C[E_4,E_6]$ has one basis element in each of these weights except twelve, which has $E_4^3,\Delta$. The first three inputs at $q^0$ in positive degree are the homogeneous terms of the product of $e^{-a/24}$ and the completed tangent factor. At weight twelve the gauge coefficient of $q$ in $e^{-aE_2/24}\Theta_\Lambda$ is
$$
          \frac{C_4}{24}-\frac{a C_2}{48}
                  +\frac{432a^2}{1152}.
$$
Subtracting $720a^2/1152$ from the $E_4^3$ term gives $b_\Lambda$. The tangent term in this degree already multiplies $E_4^3$. Thus
$$
 \begin{aligned}
 [\widehat Z_\Lambda]_0&=\frac{E_4^2}{\Delta},\\
 [\widehat Z_\Lambda]_2&=-\frac{a}{24}\frac{E_4 E_6}{\Delta},\\
 [\widehat Z_\Lambda]_4&=\left(\frac{a^2}{1152}+\frac{u}{2880}\right)
                                \frac{E_4^3}{\Delta}+b_\Lambda,\\
 [\widehat Z_\Lambda]_6&=-\left(\frac{a^3}{82944}
              +\frac{au}{69120}+\frac{v}{181440}\right)
                                      \frac{E_4^2 E_6}{\Delta}.
 \end{aligned}
$$
In particular $[q^0]E_4^2 E_6/\Delta=480-504+24=0$, the weight-two identity of [Lemma 3.14](https://arxiv.org/pdf/2108.13542#page=21). This removes the irreducible sixth gravitational trace.

## Returning to the heat units

The constants in $E_2 E_4^3/\Delta$, $E_2^2 E_4 E_6/\Delta$ and $E_2^3 E_4^2/\Delta$ are $720,-288,432$. Undo the completion. With the self-paired factor included the answer is
$$
 \begin{aligned}
 \frac{6!}{2}[q^0][Z_\Lambda]_6
 &=15(a-p)\left(b_\Lambda+\frac58a^2+\frac u4
                      +\frac{a(a-p)}4+\frac{(a-p)^2}8\right)\\
 &=15(a-p)\left(a^2+b_\Lambda-\frac{ap}{2}
                              +\frac{p^2}8+\frac u4\right).
 \end{aligned}
$$
Here $a^2+b_\Lambda$ is exactly the gauge quartic measured on the first disk. For $D_{16}^+$ this is the [orthogonal heat polynomial](../gravity/README.md). For $E_8\oplus E_8$, put $L_i=a_i-p/2$ and $c_4=(p^2-2u)/8$ as on the [strict interval](../../sugra-11d-qme/walls/slab.md). The same expression equals
$$
                     15(L_1^3-L_1 c_4+L_2^3-L_2 c_4).
$$
Thus the relative coefficient of the curvature term from the index is the one independently detected by the [four-vector probes](../exceptional/measure.md). To recover the unpolarized physical heat density multiply the reduced polynomial by $-1/(6!(2\pi i)^5)$.

The [direct comparison](hexagons.py) runs the [ordered heat integrals](../gravity/waves.py) and separately takes six labelled finite differences of the lattice constant term. On its first conserved waves it gives the following [values](hexagons.log).

| Vector slots | $E_8\oplus E_8$ open | $\mathfrak{so}_{32}$ open | Closed | Total from lattice, respectively |
|---:|---:|---:|---:|---:|
| 0 | 30 | 120 | 0 | $30,120$ |
| 2 | 3 | 6 | 0 | $3,6$ |
| 4 | $1/12$ | $1/12$ | 0 | $1/12,1/12$ |
| 6 | $-3379/2520$ | $-3379/2520$ | $-43/1260$ | $-11/8,-11/8$ |

On the second six-vector test the open and closed loops give $-31/3780$ and $31/3780$ separately.

## A prediction for every positive Fourier level

At matched $a$ and the same tangent argument let $\delta$ take exceptional minus orthogonal. The four identities immediately give
$$
 \begin{aligned}
 [\delta Z]_0=[\delta Z]_2&=0,\qquad [\delta Z]_4=\delta b,\\
 [\delta Z]_6&=\frac{a-p}{24}\,\delta b\,E_2,\\
 [q^n][\delta Z]_6&=-(a-p)\,\delta b\,\sigma_1(n)
                                  \qquad(n\ge1).
 \end{aligned}
$$
Thus the reduced massless hexagon difference times $-\sigma_1(n)/15$ gives the unpolarized degree-six index difference at level $n$. On $X=e_1+e_9$, $R=0$, one has $a=2$, $\delta b=-3$, and the sequence starting at $q^0$ is
$$
 -\frac14,\ 6,\ 18,\ 24,\ 42,\ 36,\ 72,\ 48,\ 90,\ 78,\ 108,\ 72,\ 168.
$$
For the same charge and tangent roots $(1,-1,0,0,0)$ the difference in degree six vanishes identically, although the difference in degree four remains $-3$.

The [direct replay](moments.py) counts integral and half-integral charges by squared norm and parity, multiplies out each oscillator tower and inverts the hyperbolic sine series before comparing with modular forms. It tests [784 coefficients](moments.log) on seven gauge and tangent choices, from $q^{-1}$ through $q^{12}$. Run `./replay.sh` here with Python 3, NumPy, SymPy and python-flint.
