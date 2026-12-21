# Magnetic $\mathrm{AdS}_3$ with identical radii and different central charges

On $\mathrm{AdS}_3\times(S^2)^4$ take the integer fluxes in the order $12,13,14,23,24,34$ of sphere pairs to be
$$
 (m,n,p,-p,n,m),\qquad m^2+n^2=p^2,\qquad p>0.
$$
At fixed periods the classical and first local eight-derivative contributions to the Brown–Henneaux central charge are
$$
 \boxed{\begin{aligned}
 c^{(0)}&=\frac{p^3}{\sqrt3},\\
 \delta c&=\frac{\sqrt3\,p}{32}
 \left(20+132\frac{m^2n^2}{p^4}-81\frac{m^4n^4}{p^8}\right).
 \end{aligned}}
$$
The calculation uses the [proposed eleven-dimensional action](README.md). The [integral Chern–Simons levels](levels.md) determine the splitting at fixed $p$. These are local gravitational observables of nonsupersymmetric solutions. The [complete two-derivative bosonic test](helicity.md) reduces to the homogeneous criterion below. The [probe calculation](probe.md) treats compact Euclidean membranes and five-branes with zero worldvolume three-form.

## Magnetic family and quantization

Use the area forms $\sigma_i$ and flux components $f_{ij}$ of [Figueroa-O'Farrill, §4.6.5](https://arxiv.org/abs/1112.4967) and [Wulff, (2.54)](https://arxiv.org/pdf/1611.06139#page=15). The indices label surfaces, with $f_{ji}=f_{ij}$ for distinct labels. Write $F=G_4$. For the general four-surface product the two-derivative equations are
$$
\begin{aligned}
 F&=\sum_{\substack{i<j\\\text{surface pairs}}} f_{ij}\,\sigma_i\wedge\sigma_j,
 &|F|^2&=\sum_{\substack{i<j\\\text{surface pairs}}}f_{ij}^2,\\
 f_{12}f_{34}+f_{13}f_{24}+f_{14}f_{23}&=0,
 &-\frac1{L^2}&=-\frac{|F|^2}{12},\\
 K_i&=\frac12\sum_{\substack{j\ne i\\\text{other surfaces}}} f_{ij}^2-\frac{|F|^2}6 .
\end{aligned}
$$
Here $L$ is the anti-de Sitter radius and $K_i$ the Gaussian curvatures. In particular $F\wedge F=0$. All Pontryagin forms vanish because the curvature is block diagonal and no block has dimension four.

For equal $K_i$ the incident sums of squares are equal, so opposite edges have equal squared flux. By reversing orientations and permuting spheres one can choose
$$
 f_{12}=f_{34},\quad f_{13}=f_{24},\quad f_{14}=-f_{23},\quad
 f_{12}^2+f_{13}^2=f_{14}^2.
$$
Indeed the three complementary products sum to zero, and a single reversal flips all three product signs. Then $K_i=1/L^2$, $f_{14}^2=3/L^2$. By [shifted quantization](https://arxiv.org/pdf/hep-th/9609122#page=2) the shift vanishes on this product. With the membrane tension of (2.1),
$$
 \frac{T_{\mathrm{M2}}}{2\pi}\int_{S_i^2\times S_j^2} F
 =\frac{(4\pi L^2)^2 f_{ij}}{(2\pi\ell_p)^3},
 \qquad
 L^3=\frac{\pi p\,\ell_p^3}{2\sqrt3},
 \qquad
 L(f_{12},f_{13},f_{14})=\frac{\sqrt3}{p}(m,n,p).
$$
For the gravitino on $\mathrm{AdS}_3$ the external connection is $\nabla_\mu+\Gamma_\mu\Gamma(F)/12$. Its integrability requires eigenvalue $36/L^2$ of $\Gamma(F)^2$. The four commuting surface area matrices have eigenvalues $\pm\mathrm i$. Hence the possible absolute flux eigenvalues are $2|f_{12}\pm f_{13}|$ and $2|f_{14}|$, all at most $2\sqrt6/L<6/L$.

## Local action

Parallelism eliminates every differentiated term. The remaining scalar is the sum of $t_8t_8R^4,E/4,\mathcal L_{(3,2,0)},\mathcal L_{(2,4,0)},\mathcal L_{(1,6,0)},\mathcal L_{(0,8,0)}$ in [Appendix G](https://arxiv.org/abs/2612.29286v1). The [component contraction](surfaces.py) uses all $36+25+24+118+172+147=522$ monomials before the field equations.

* At a flux vertex the three pairings of its slots have signs $+,-,+$. Each pair carries the area form of one of two different surfaces. At an internal curvature vertex the two pairs carry the same area form, since $R_{abcd}=K_i(\sigma_i)_{ab}(\sigma_i)_{cd}$ on that factor.
* Every area-form circuit of odd length vanishes. An even circuit of length $2j$ contributes $2(-1)^j$, times the signs of reversed slots. Assign one surface to each circuit with the preceding equalities and inequalities. Sum the resulting monomials.
* A connected curvature-only component can also be external. Expand each constant-curvature tensor as a difference of the two metric pairings. Each closed metric loop gives the block dimension, including in Lorentz signature.

The [six-flux identity](ads.py) divides the difference of the direct polynomial and its invariant expression by $f_{12}f_{34}+f_{13}f_{24}+f_{14}f_{23}$ with zero remainder. All 147 pure flux polynomials also agree separately with [the binary section](README.md) on three complementary plane pairs. Replacing the external dimension by five and omitting one surface recovers every coefficient of (E.2) at zero Weyl curvature.

For a single common surface $f_{23}=f_{24}=f_{34}=0$, use $q,p$ here in the sense of (E.2), the sum and the pairwise product sum of $f_{12}^2,f_{13}^2,f_{14}^2$. The answer is
$$
 \mathcal L_8=\frac49(q^2-3p)(91q^2-81p).
$$
In particular it vanishes at equal absolute flux, the $\mathrm{AdS}_3\times S^2\times T^6$ solution. On the equal-radius four-sphere product, returning to the integer periods,
$$
\begin{aligned}
 \mathcal L_8
 &=-\frac{64}{9}\big(20f_{14}^8+132 f_{12}^2 f_{13}^2 f_{14}^4-81 f_{12}^4 f_{13}^4\big)\\
 &=-\frac{576}{L^8}\left(20+132\frac{m^2n^2}{p^4}-81\frac{m^4n^4}{p^8}\right).
\end{aligned}
$$
At $f_{12}=0$, $f_{13}=f_{14}=1$, the six contributions in the displayed class order give
$$
 \frac{448}3-\frac{5632}{27}-\frac{107008}{81}-18816
 -\frac{6520822792}{45}+\frac{58695527048}{405}
 =-\frac{1280}9 .
$$

## Fixed flux and the two central charges

With $16\pi G_{11}=2\kappa_{11}^2=(2\pi)^8\ell_p^9$ and the Lorentzian action, [Kraus–Larsen, §2](https://arxiv.org/abs/hep-th/0506176) gives the stationary value of
$$
 -\frac{3}{8G_{11}}L_{\mathrm{AdS}}^3\operatorname{Vol}((S^2)^4)
 \left(R-\tfrac12|F|^2+\frac{\pi^2\ell_p^6}{18432}\mathcal L_8\right).
$$
There is no three-dimensional gravitational Chern–Simons term from $A_3\wedge X_8$, since its coefficient contains an internal Pontryagin four-form. Thus $c_L=c_R$ through these local contributions. At trial radii $L_{\mathrm{AdS}}=hL$ and $rL$ on the four spheres, fixed periods scale the flux components by $r^{-4}$. After removing $L(4\pi L^2)^4$ the leading expression inside the geometric prefactor becomes
$$
 h^3r^8\left(-\frac6{h^2}+\frac8{r^2}-\frac6{r^8}\right).
$$
At $h=r=1$ its value, gradient and Hessian are
$$
 -4,\qquad 0,\qquad
 \begin{pmatrix}12&96\\96&-96\end{pmatrix}.
$$
The three relative radius derivatives vanish also in the correction. The double transposition $(14)(23)$ fixes the flux. Each of $(12)(34)$ and $(13)(24)$ flips only the two coefficients $f_{14},f_{23}$. Reversing spheres two and three then gives $-F$. All six scalar classes are even in $F$, so their radius derivatives agree by transitivity. Equivalently, differentiate the off-shell polynomial separately on each sphere as in the [replay](ads.log). Terms linear in $\nabla F$ vary by integration by parts against parallel coefficients. The parity-odd curvature source vanishes. The common radii therefore continue by the invertible Hessian. Their shifts drop out of the first correction to the critical value,
$$
 c^{(0)}=\frac{3L(4\pi L^2)^4}{2G_{11}},\qquad
 \frac{\delta c}{c^{(0)}}=-\frac{\pi^2\ell_p^6 L^2}{73728}\mathcal L_8.
$$
The replay also inserts the two radius shifts into the curvature derivative formula for the Wald charge and obtains the same result.

## Leading homogeneous stability test

Let the four radii vary as $L e^{u_i}$ and multiply the three-dimensional Einstein-frame metric by $\exp(-4\sum_{i\ \text{sphere}}u_i)$ in the uplift. Reduction gives the kinetic matrix $4I+8\mathbf1\mathbf1^t$ in the convention $-\tfrac12$ times the kinetic pairing, with $\mathbf1=(1,1,1,1)^t$. The fixed-period potential is
$$
 L^2 V=e^{-4\sum_{i\ \mathrm{sphere}}u_i}
 \left[-2\sum_{i\ \mathrm{sphere}}e^{-2u_i}
 +\frac12\sum_{\substack{i<j\\\mathrm{sphere\ pairs}}}
 L^2 f_{ij}^2e^{-4u_i-4u_j}\right].
$$
At the origin its Hessian has diagonal $72$ and off-diagonal $32+8L^2 f_{ij}^2$. Diagonalizing against the kinetic matrix in the sign patterns $++++,++--,+-+-,+--+$ gives the four squared masses in units of $L^{-2}$,
$$
 6,\qquad 12m^2/p^2-2,\qquad 12n^2/p^2-2,\qquad10 .
$$
The $\mathrm{AdS}_3$ Breitenlohner–Freedman bound is met in this sector exactly when
$$
 12\min(m^2,n^2)\ge p^2 .
$$
For $p=65$ the fluxes $(16,63)$ fail with lightest eigenvalue $-5378/4225$. The pairs $(33,56)$ and $(39,52)$ pass with $4618/4225$ and $58/25$ respectively. The latter two have the same leading metric and distinct corrections since $20+132t-81t^2$ is strictly increasing for $0\le t=m^2n^2/p^4\le1/4$. All periods can be scaled by a common integer to reach arbitrarily large radius. The [single-sphere harmonic calculation](one_sphere.md) handles all positive degrees on one active factor.

~~~sh
python3 -B ads.py | cmp - ads.log
~~~
