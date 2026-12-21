# Spin-zero harmonics on one sphere of the magnetic solution

On the [equal-radius solution](ads.md), excite a spherical harmonic of degree $\ell\ge1$ on any one sphere and retain singlets on the other three. For the two-derivative bosonic equations, in units of the common radius $L$,
$$
 \begin{array}{c|c|c}
 \ell&\text{scalar modes per harmonic}&\text{squared masses times }L^2\\ \hline
 1&7&\text{one in }(-1/2,0),\ \text{six positive}\\
 \ell\ge2&8&\text{all positive}
 \end{array}
$$
This holds for every integer flux triple of the family. In particular none of these modes violates the bound $-1$.

## Five-dimensional reduction

Keep the first sphere and set $L=1$ in the local equations. Use $i=2,3,4$ as spectator labels. In that order, the incident and complementary magnetic components are the columns
$$
 f=(f_{12},f_{13},f_{14})^t,\qquad
 \widetilde f=(f_{34},f_{24},f_{23})^t,\qquad
 f^tf=\widetilde f^t\widetilde f=6,\quad f^t\widetilde f=0 .
$$
Products of columns use the Euclidean pairing of the spectator labels. Let $u_i$ be logarithmic radii and $s$ their sum. The five-dimensional metric is in Einstein frame,
$$
 ds_{11}^2=e^{-4s/3}ds_5^2+
 \sum_{i\ \mathrm{spectator}}e^{2u_i}ds_i^2 .
$$
Use the fixed unit sphere area forms in the four-form expansion. Its terms are the five-dimensional four-form, the three two-forms $F_i$ wedged with their spectator area forms, and the three constant complementary flux terms. The background $F_i=f_{1i}\sigma_1$ uses the area form on the active sphere. Dualizing the five-dimensional four-form gives the one-form $d\chi-\widetilde f^t A$ with $dA_i=F_i$ locally. Indeed the four-form equation along the spectator volume sets the derivative of its dual, including the factor $e^{4s}$, equal to $-\widetilde f^t F$.

Writing $I$ for the identity and $\mathbf1$ for the column of ones on the three spectators, reduction of (2.1) gives the kinetic matrix $G$, Maxwell couplings $Z_i$ and potential $V$,
$$
\begin{aligned}
 G&=4I+\tfrac83\mathbf1\mathbf1^t,& Z_i&=e^{4s/3-4u_i},\\
 V&=e^{-4s/3}\sum_{i\ \mathrm{spectator}}
 \left(-2e^{-2u_i}+\tfrac12\widetilde f_i^2 e^{-4s+4u_i}\right).
\end{aligned}
$$
The kinetic terms are $-1/2$ times the corresponding form norms, with $e^{-4s}$ for the dual one-form. The powers follow from the volume $e^{-4s/3}$ and one $e^{4s/3}$ per external inverse metric. For the Einstein term the spectator kinetic contributions are $-2\sum_{i\ \mathrm{spectator}}|du_i|^2-4|ds|^2/3$. The remaining Chern–Simons terms have zero linearized Maxwell source in the scalar sector since $\sigma_1\wedge\delta F_i=0$ there.

Let $D$ be diagonal with entries $f_{1i}$, and $B$ the matrix of logarithmic derivatives of $Z_i$. At $u=0$, $V=-3$ and $V+\tfrac12 f^t\operatorname{diag}(Z_i)f$ is stationary. Its Hessian $H$ is
$$
\begin{aligned}
 B&=\tfrac43\mathbf1\mathbf1^t-4I,\\
 H&=-2(2I+\tfrac43\mathbf1\mathbf1^t)^2
 +\tfrac12(4I-\tfrac{16}3\mathbf1\mathbf1^t)D^2(4I-\tfrac{16}3\mathbf1\mathbf1^t)
 +\tfrac12 BD^2B .
\end{aligned}
$$

## Constraints and physical modes

Write $-\nabla^2Y=\lambda Y$ on the unit sphere, $\lambda=\ell(\ell+1)$, and $\Box_3\phi=x\phi$ on unit $\mathrm{AdS}_3$. The spectral parameter is $x$ in units $L^{-2}$. Gauge away the external Hessian, the two mixed metric gradients and the external vector gradients. Use
$$
 \delta u=u\,\phi Y,\qquad
 \delta A=\phi(P*_2 dY+Q\,dY),\qquad
 \delta\chi=\chi\,\phi Y ,
$$
where $u,P,Q$ are columns of amplitudes and $\chi$ on the right is the scalar amplitude. The external Maxwell and dual scalar equations give
$$
 \lambda Q+\widetilde f\chi=0,\qquad
 x\chi=\lambda(\chi-\widetilde f^t Q)=(\lambda+6)\chi .
$$
Since $f^tQ=0$, the odd sphere metric has no mixed source. Its trace-free tensor is the symmetrized gradient of $*_2dY$ and has divergence $(2-\lambda)*_2dY/2$. It vanishes at $\ell=1$ and its coefficient is constrained to zero otherwise.

Take $T\phi Y$ to be the internal metric trace on the active sphere. The trace-free external Einstein equation fixes $\delta g_{\mu\nu}=-g_{\mu\nu}T\phi Y$. In the internal metric take the remaining trace-free part to be
$$
 C\phi(\nabla_a\nabla_bY+\lambda g_{ab}Y/2).
$$
The mixed Einstein equation is
$$
 3T+(2-\lambda)C=2f^t P .
$$
For the dipole the tensor multiplying $C$ is identically zero, leaving $T=2f^t P/3$. For higher harmonics $C$ is determined. The other sphere equations follow from the contracted Bianchi identity. Once the matter, mixed and external trace-reversed equations hold, the external divergence fixes the remaining trace to zero on propagating modes. Its internal divergence then vanishes, and there is no transverse traceless tensor on the round two-sphere.

Using $d*_2dY=-\lambda Y\sigma_1$, the scalar, transverse Maxwell and external trace equations are
$$
\begin{aligned}
 xG u&=(\lambda G+H)u-\lambda BDP-\tfrac12 BDf\,T,\\
 xP&=-DBu+(\lambda I+\widetilde f\widetilde f^t)P+2 f T,\\
 xT&=-\tfrac23 f^tDBu+\tfrac{2\lambda}3 f^tP+(\lambda+6)T .
\end{aligned}
$$
For example the Maxwell density varies by $-2T$ from the total volume and the two sphere inverse metrics together. In the external Ricci equation the source multiplying the metric is $V/3-\sum_{i\ \mathrm{spectator}}Z_i|F_i|^2/6$. Varying it and using stationarity gives $-f^tDBu/3+\lambda f^tP/3+T$, in addition to the background metric variation $2T$.

## Exact spectrum test

Let $M$ be the matrix on the right after multiplication of the first equation by $G^{-1}$. For $\lambda>2$, it is self-adjoint for the positive matrix
$$
 \begin{pmatrix}
 G&0&0\\
 0&\lambda I+\dfrac{\lambda ff^t}{\lambda-2}&-\dfrac{3\lambda f}{2(\lambda-2)}\\
 0&-\dfrac{3\lambda f^t}{2(\lambda-2)}&\dfrac{6\lambda-3}{2(\lambda-2)}
 \end{pmatrix}.
$$
On the normalized $f$ direction and the trace the determinant is $3\lambda(\lambda+1)/(\lambda-2)$. For $\lambda=2$ eliminate $T$ and use $\operatorname{diag}(G,2I+ff^t/3)$. Thus the eigenvalues are real.

With $t=m^2n^2/p^4$ from the [integer periods](ads.md), the dipole determinant is
$$
\begin{aligned}
 \det(M+yI)={}&y^6+44y^5+(708+144t)y^4+(5024+4032t)y^3\\
 &+(14656+34560t)y^2+(10752+92160t)y+6912(4t-1).
\end{aligned}
$$
The constant is negative, since $m^2=n^2$ is impossible for a nonzero integer solution. The polynomial increases strictly for $y\ge0$ and its value at $1/2$ is $(5304384t+179305)/64$.

For $\lambda\ge6$ expand $\det(M+yI)$ in $y,\lambda-6,t$. The [exact expansion](one_sphere.py) conjugates the transverse block by $D$, cancels the flux factors and uses the squared fraction $m^2/p^2$ and its complement. Symmetry eliminates the individual fractions in favor of their product by quadratic division. Polynomial continuation includes the cases $mn=0$. At each degree in $y$ the [counts and minima](one_sphere.log) of the nonzero coefficients are

| degree | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| count | 12 | 11 | 10 | 8 | 6 | 4 | 2 | 1 |
| minimum | 1 | 7 | 21 | 35 | 35 | 21 | 7 | 1 |

The constant is $414720$. This proves strict positivity for $y\ge0$, excluding every nonpositive eigenvalue. Permutations and the [parity symmetry](ads.md#fixed-flux-and-the-two-central-charges) give the other active spheres.

~~~sh
python3 -IB one_sphere.py | cmp - one_sphere.log
~~~
