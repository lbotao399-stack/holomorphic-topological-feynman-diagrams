# The sphere free energy from ABJM to massive IIA

**[P+C]** At the level of the two-derivative bulk action and
the leading continuum matrix saddle, the two calculations agree
throughout the crossover. Set $n_4=0$, $n_6=N$, $n_2=k>0$ and
$n_0>0$ in the Page dictionary AJTZ (5.35). Thus the signed
levels are $(k+n_0,-k)$. Use their unshifted integers throughout.

Let $Y$ be the unique real root greater than $k$ of the flux
equation

$$
 4Y^3-3 k^2Y=k^3+3n_0^2N .
$$

For the real free energy on a unit three-sphere the result is

$$
\boxed{\displaystyle
 F_{\rm grav}=\operatorname{Re}F_{\rm saddle}
 =\frac{\sqrt{3}\pi}{10 n_0^3}
    (Y^2-k^2)^{3/2}(4Y^2+k^2) .}
$$

The [matrix calculation](saddle.md) derives the cubic from the
endpoint equation, including the matter determinant strip.
This comparison is conditional on the continuum saddle describing
the matrix integral. It makes no assumption of exact equality
at finite $N$. For the geometry use [the Page periods](periods.md)
of the smooth symmetric $\mathbb{CP}^3$ branch.

## 1. Ten-dimensional Einstein term

In the string-frame action keep $e^{-2\Phi}$ in the integrand,
so $16\pi G_{10}=(2\pi)^7l_s^8$. AJTZ use AdS Killing-spinor
parameter $\mu=2$. The warp factor multiplying a **unit** AdS
metric is $e^{2A}/4$. Two powers of this factor come from the
external volume, and its inverse from the four-dimensional scalar
curvature. Thus the renormalized Einstein action of unit
Euclidean $\mathrm{AdS}_4$ gives

$$
 F_{\rm grav}=\frac{\pi}{2G_4}
 =\frac{\pi}{2G_{10}}
 \int_{M_6}\frac{e^{2A}}{4}e^{-2\Phi}\,\mathrm{vol}_6 .
$$

For the first equality the on-shell scalar curvature is $-12$,
the cosmological term in the integrand adds six, and the
renormalized hyperbolic volume is $4\pi^2/3$. Indeed the volume
to radial cutoff $r$ is
$2\pi^2(\cosh^3 r/3-\cosh r+2/3)$ from integrating $\sinh^3 r$.
Removing the divergent powers gives the stated finite part.

With $x$ the PPT coordinate and $x_+$ its positive endpoint,
the angular volume from the spheres and the oriented fibre
area give

$$
 \mathrm{vol}_6=
 -\frac{L^2 e^{4A} w_1 w_2}{512}\,
 \frac{dx}{x_+}\wedge da\wedge J_1\wedge J_2 .
$$

AJTZ (5.11) gives
$e^{-2\Phi}=c^2 e^{-6A}(-C_{t,\psi})/(\sin^2(2t)\cos^2(2\psi))$.
The solution satisfies

$$
 \frac{-C_{t,\psi}w_1w_2}{\sin^2(2t)\cos^2(2\psi)}
 =4\left(1-\frac{x^2}{x_+^2}\right)(1-x_+^2x^2).
$$

The warp powers cancel. Reversing the integral from north to
south and including the angle of period $4\pi$,

$$
\begin{aligned}
 \int_{M_6}\frac{e^{2A}}{4}e^{-2\Phi}\mathrm{vol}_6
 &=\frac{(4\pi)^3 L^2 c^2}{512}
   \int_{-x_+}^{x_+}
   \left(1-\frac{x^2}{x_+^2}\right)(1-x_+^2x^2)\frac{dx}{x_+}\\
 &=\frac{\pi^3 L^2c^2}{30}(5-x_+^4),\\
 F_{\rm grav}&=\frac{2}{15\pi^2}
 \left(\frac{L}{l_s}\right)^8
 \frac{5-x_+^4}{g_s^2(1+3x_+^4)}.
\end{aligned}
$$

## 2. Eliminating the shooting parameter

For the more general integer fluxes of [the period calculation](periods.md),
the same result reads

$$
 F_{\rm grav}=
 \frac{\sqrt{3}\pi}{10}
 \frac{(n_2^2-2n_0n_4)^{5/2}}{|n_0|^3}
 \frac{x_+^6(5-x_+^4)}{(1-x_+^4)^{5/2}} .
$$

At equal ranks take $Y=k/\sqrt{1-x_+^4}$. The positive square
root of the flux-ratio equation gives

$$
 k^3+3n_0^2N=(1+3x_+^4)Y^3=4Y^3-3k^2Y .
$$

The rightmost expression increases strictly for $Y>k$, starting
at $k^3$. Substituting $x_+^4=1-k^2/Y^2$ yields the boxed
result. In particular

$$
 \frac{dN}{dY}=\frac{4Y^2-k^2}{n_0^2},\qquad
 \frac{\partial F_{\rm grav}}{\partial N}
 =\frac{\pi Y}{2n_0}\sqrt{3(Y^2-k^2)} .
$$

## 3. Limits with their coefficients

For $n_0^2 N/k^3\to0$ use the factorization

$$
 (Y-k)(2Y+k)^2=3 n_0^2 N,\qquad
 \frac{Y}{k}\longrightarrow1 .
$$

It follows exactly that

$$
 \frac{F_{\rm grav}}{\sqrt{k}N^{3/2}}
 =\frac{9\pi}{10}
  \frac{(1+Y/k)^{3/2}(1+4Y^2/k^2)}{(1+2Y/k)^3}
 \longrightarrow\frac{\pi\sqrt{2}}{3}.
$$

This is the ABJM coefficient of
[Herzog, Klebanov, Pufu and Tesileanu, §2](https://arxiv.org/abs/1011.5487).
For $n_0^2N/k^3\to\infty$,

$$
 \frac{k}{Y}\longrightarrow0,\qquad
 \frac{Y^3}{n_0^2 N}\longrightarrow\frac{3}{4},
$$

and

$$
 \frac{F_{\rm grav}}{n_0^{1/3}N^{5/3}}
 \longrightarrow
 \frac{2\sqrt{3}\pi}{5}\left(\frac{3}{4}\right)^{5/3}
 =\operatorname{Re}\left(
 \frac{3^{5/3}\pi}{5\cdot2^{4/3}}e^{-i\pi/6}\right).
$$

This is the two-node coefficient in
[Hong and Liu, (1.2)](https://arxiv.org/abs/2103.17033)
and [Liu and Saskowski, (1.3)](https://arxiv.org/abs/2106.03901).
These are limits of the leading functional. They do not fix
subleading higher-curvature or string loop corrections.

## 4. A second observable

At a pole the string-frame warp has vanishing first derivative.
A fundamental string on the circular minimal disk in Euclidean
AdS with its internal coordinates fixed there is stationary.
The internal $B$-field has zero pullback. The disk at cutoff
$r$ has area $2\pi L^2(\cosh r-1)$ and the perimeter counterterm
subtracts $2\pi L^2\sinh r$. Hence

$$
 -S_{\rm disk}^{\rm ren}=\frac{L^2}{l_s^2}
  =4\pi^2l^2=\frac{\pi}{n_0}\sqrt{3(Y^2-k^2)}
  =\operatorname{Re} z_* ,
$$

where $z_*$ is the positive endpoint of the
[matrix-model cut](saddle.md). This compares the classical
disk with the exponential scale at that endpoint. No
classification of supersymmetric string embeddings is used.
