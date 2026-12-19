# The complex matrix saddle at finite level ratio to the cut length

**[P+C for the continuum functional]** Use the two-node localized
integral [Hong and Liu, (1.3)](https://arxiv.org/abs/2103.17033),
with equal ranks, scalar $R=1/2$ and signed levels
$(k+n_0,-k)$, $k,n_0>0$. In the crossover let $N\to\infty$
with $n_0$ fixed and $k/N^{1/3}$ tending to a finite positive
value. Keep the actual levels in the formulas.

## 1. Continuum limit on the paired cut

Extend the paired eigenvalues of [Herzog, Klebanov, Pufu and
Tesileanu, (7)–(12)](https://arxiv.org/abs/1011.5487) to a
complex centre $z$ and a complex separation $i\delta(z)$,

$$
 \lambda=z+\frac{i}{2}\delta(z),\qquad
 \widetilde\lambda=z-\frac{i}{2}\delta(z).
$$

Use a reflection-symmetric cut of length of order $N^{1/3}$
with increasing real part, bounded separation and real
probability measure $\rho(z)dz$ of integral one. With the
density interpreted along the complex curve, the leading
functional for $-\log Z$ is

$$
 F_{\rm saddle}=
 \int dz\,\left[
 N\rho\left(-\frac{i n_0 z^2}{4\pi}
            +\frac{k z\delta}{2\pi}\right)
 +(N\rho)^2(\pi^2-\delta^2)\right].
$$

The precise scaling statement concerns the action divided by
$N^{5/3}$ on this ansatz. The classical term per pair is exactly

$$
 -\frac{i}{4\pi}\left((k+n_0)\lambda^2-k\widetilde\lambda^2\right)
 =-\frac{i n_0z^2}{4\pi}
   +\frac{(2k+n_0)z\delta}{4\pi}
   +\frac{i n_0\delta^2}{16\pi}.
$$

The last term and the part $n_0z\delta/(4\pi)$ have zero
rescaled limit. In the logarithms of the pair determinants
order the centres by increasing real part. For each pair of
distinct centres the linear terms of the two vector factors
and two matter factors cancel identically.

Let $s=d\operatorname{Im}z/d\operatorname{Re}z$ be the local
slope. At positive real separation $u$, the remaining leading
integral for the ordered pair is

$$
\begin{aligned}
 2\int_0^\infty du\,\big[&
 \log(1+e^{-(1+is)u+i\delta})
 +\log(1+e^{-(1+is)u-i\delta})\\
 &-2\log(1-e^{-(1+is)u})\big]
 =\frac{\pi^2-\delta^2}{1+is}.
\end{aligned}
$$

For real $-\pi<\delta<\pi$ expand the logarithms. Multiplying
the integral by $1+is$ gives the absolutely convergent series

$$
 4\sum_{\substack{j\ge1\\\mathrm{logarithm\ series}}}
 \frac{1+(-1)^{j+1}\cos(j\delta)}{j^2}=\pi^2-\delta^2 ,
$$

by the Fourier series of $\delta^2$ on this interval.
For complex $\delta$, analytically continue the logarithms
from zero. A matter zero along the integration ray requires
$\operatorname{Re}\delta+s\operatorname{Im}\delta$ to be an
odd multiple of $\pi$. The identity therefore holds throughout

$$
 \left|\operatorname{Re}\delta+s\operatorname{Im}\delta\right|<\pi .
$$

The density relative to $d\operatorname{Re}z$ is $(1+is)\rho$.
Its square and the denominator $1+is$ in the integral give
precisely $\rho^2dz$.

For a fixed smooth scaled cut in a closed substrip this limit
can also be taken on equal-mass discretizations. Require the
scaled real density to be bounded above and bounded away from
zero, and the cut and separation to have bounded first two
derivatives in the scaled coordinate. The real mesh in unscaled
units is between positive constants times $N^{-2/3}$. For
$u$ in a fixed compact interval away from zero, curvature and
variation of the separation give errors bounded by a constant
times $(u^2+u)N^{-1/3}$. At large $u$ the pair kernel is bounded
by a constant times $e^{-u}$, and near zero by a constant times
$1+|\log u|$. The mesh bounds give vanishing rescaled tails as
the compact interval exhausts the positive axis. The diagonal
matter terms and the factorials are bounded in magnitude by a
constant times $N(1+\log N)$. This yields the local functional
on the smooth ansatz. For the variational formula
at the first wall take the continuous limit from
$\delta\mapsto\alpha\delta$ with $0<\alpha<1$. Section 5
below checks the real action at the saturated cut directly.

## 2. Variation and endpoint

Let $\mu$ enforce $\int N\rho\,dz=N$. Variation at fixed
interior point gives

$$
 N\rho\delta=\frac{kz}{4\pi},\qquad
 2\pi^2N\rho=\mu+\frac{i n_0 z^2}{4\pi}.
$$

After eliminating the fields, the density of the constrained
functional $F_{\rm saddle}-\mu\int N\rho\,dz$ is

$$
 -\frac{1}{4\pi^2}\left(\mu+\frac{i n_0 z^2}{4\pi}\right)^2
 +\frac{k^2 z^2}{16\pi^2}.
$$

The integrand is holomorphic so only moving endpoints give
a contour variation. Its endpoint value must vanish. At the
right endpoint $z_*$ continue the ABJM choice $\delta=\pi$.
The endpoint and normalization equations become

$$
 \mu+\frac{i n_0 z_*^2}{4\pi}=\frac{kz_*}{2},\qquad
 N=\frac{1}{\pi^2}\left(\mu z_*+\frac{i n_0 z_*^3}{12\pi}\right).
$$

Hence

$$
 6N=3k\left(\frac{z_*}{\pi}\right)^2
       -i n_0\left(\frac{z_*}{\pi}\right)^3 .
$$

The variable $k-i n_0 z_*/\pi$ is a root of
$u^3-3k^2u+2k^3+6n_0^2 N=0$. Denote half the negative of
the real root by $Y$. Then

$$
\begin{aligned}
 4Y^3-3k^2Y&=k^3+3n_0^2 N,\qquad Y>k,\\
 u^3-3k^2u+2k^3+6n_0^2 N
 &=(u+2Y)\big((u-Y)^2+3(Y^2-k^2)\big).
\end{aligned}
$$

Take the root with negative imaginary part so the right
endpoint has positive real part,

$$
 z_*=\frac{\pi}{n_0}\left(\sqrt{3(Y^2-k^2)}+i(Y-k)\right).
$$

## 3. The real measure and the matter poles

Write $z=\pi(x+i v(x))/n_0$ in this section and
$x_*=\sqrt{3(Y^2-k^2)}$. These are matrix eigenvalue coordinates.
The chemical potential and integrated density from the midpoint are

$$
 \frac{n_0\mu}{\pi}=\frac{x_*Y}{2}-\frac{i x_*^2}{6},\qquad
 \int_0^z N\rho\,dz
 =\frac{1}{2\pi^2}\left(\mu z+\frac{i n_0 z^3}{12\pi}\right).
$$

Reality of the second expression is equivalent to

$$
 v(2x_*Y-xv)=\frac{x(2x_*^2-x^2)}{3}.
$$

The smooth solution vanishing at the midpoint obeys

$$
 x_*Y-xv=
 \sqrt{x_*^2 k^2+\frac{(x_*^2-x^2)^2}{3}}.
$$

The function $v$ is odd and gives $v(x_*)=Y-k$.
In particular

$$
 \operatorname{Re}\rho=\frac{x_*Y-xv}{4\pi n_0 N}>0,\qquad
 v'=-\frac{\operatorname{Im}\rho}{\operatorname{Re}\rho},\qquad
 N\rho\frac{dz}{dx}=\frac{\pi N}{n_0}
     \frac{|\rho|^2}{\operatorname{Re}\rho}>0 .
$$

To test the strip, multiply $\delta$ by $\rho$ before taking
the real part,

$$
 \operatorname{Re}\delta+v'\operatorname{Im}\delta
 =\frac{\operatorname{Re}(\rho\delta)}{\operatorname{Re}\rho}
 =\frac{\pi kx}{\sqrt{x_*^2 k^2+(x_*^2-x^2)^2/3}} .
$$

Its absolute value is at most $\pi |x|/x_*$. The first wall
is met only at the endpoints, and the scaled density stays
positive there for finite positive $k/N^{1/3}$.

## 4. Matching the action

Integrating the constrained density gives

$$
 F_{\rm saddle}=\mu N
 -\frac{1}{2\pi^2}
 \left(\mu^2 z_*+\frac{i n_0\mu z_*^3}{6\pi}
       -\frac{n_0^2 z_*^5}{80\pi^2}\right)
 +\frac{k^2 z_*^3}{24\pi^2}.
$$

The real part, by the cubic and its complex conjugate, is

$$
 \operatorname{Re}F_{\rm saddle}
 =\frac{\sqrt{3}\pi}{10n_0^3}
 (Y^2-k^2)^{3/2}(4Y^2+k^2).
$$

The phase of this functional in the branch continued from
zero separation is

$$
 \operatorname{Im}F_{\rm saddle}=
 -\frac{\pi}{30n_0^3}
 (12Y^5-25k^2Y^3+15k^4Y-2k^5).
$$

For a check at the massive end, take $k/Y\to0$ within this
homogeneous answer. The cubic yields

$$
 \lim_{k/Y\to0}
 \frac{\displaystyle\operatorname{Im}F_{\rm saddle}
       +\frac{2\pi}{5n_0^3}
         \left(\frac{3n_0^2 N}{4}\right)^{5/3}}
      {\pi k^2 N/n_0}
 =\frac{1}{4}.
$$

Indeed $(3n_0^2N/4)/Y^3=1-3(k/Y)^2/4-(k/Y)^3/4$.
This extracts precisely the part enhanced by $k^2$ in
[Hong and Liu, (1.7)](https://arxiv.org/abs/2103.17033),
since $(k_1-k_2)^2=(2k+n_0)^2$ in the signed-level convention.
The crossover discards the terms of smaller degree in $k$ at
that order.

Independently, stationarity gives
$\partial_N\operatorname{Re}F_{\rm saddle}=\operatorname{Re}\mu=\pi x_*Y/(2n_0)$ at fixed levels. This equals the
[gravitational derivative](free_energy.md), and both functions
vanish on continuation to $Y=k$.

For the continuum fundamental Wilson insertion the two
integrands are $\rho e^{z\pm i\delta/2}dz$. The end with
largest real part is unique and $\rho(z_*)\ne0$.
Integration by parts in the scaled coordinate gives the
leading endpoint term $\rho(z_*)e^{z_*\pm i\pi/2}$ for each
node separately. Their common exponential scale is the
[renormalized disk action](free_energy.md).

## 5. Checking the finite determinant at the endpoints

The real action on the equal-mass discretization also has the
same rescaled limit with the separation left at its critical
value. To check the only nonuniform logarithm, use the real
coordinate $\xi=x/x_*$ and let $\eta$ be the distance of a pair's
midpoint in $\xi$ from the nearer endpoint. Let $u>0$ again be
the unscaled real separation. At the right endpoint

$$
 \left.\frac{d}{d\xi}
 \left(\operatorname{Re}\delta+v'\operatorname{Im}\delta\right)
 \right|_{\xi=1}=\pi,\qquad \operatorname{Im}\delta(1)=0 .
$$

Thus the two complex numbers $1+i v'(x_*)$ and
$i\,d\delta/d\xi|_1$ are linearly independent over the reals.
Their real two by two determinant is $\pi$. At a candidate
matter zero the argument of the exponential measured from the
zero is, up to an overall sign,

$$
 (1+i v'(x_*))u
 \ \pm\ i\left.\frac{d\delta}{d\xi}\right|_1\eta
 +\text{a remainder bounded by }C(u+\eta)^2
$$

for a uniform constant $C$. This follows by expanding the
difference of centres and the average separation about the
endpoint. The bound is uniform at fixed positive limiting
$k/N^{1/3}$. Hence the modulus is bounded below by a positive
constant times $u+\eta$ for sufficiently small $u,\eta$.
The opposite endpoint follows by reflection. For same-node
factors the separation difference is bounded by a constant
times $u/N^{1/3}$, so their only zero is the ordinary one
at $u=0$. Away from the endpoint neighbourhoods use the
strict strip and compactness as in §1. This proves the
integrable logarithmic bound for every distinct pair.
For diagonal terms the midpoint rule stays at least a constant
times $1/N$ from the wall, so these cost at most a constant
times $N(1+\log N)$ in total.

The [discrete check](discrete.py) takes integer $s=1,\ldots,6$
with $k=3s$, $n_0=5$, $N=9s^3$, $Y=6s$. Each centre is a
midpoint in cumulative probability, enclosed by 105 bisections.
For a distinct pair $i,j$ it evaluates the logarithm of the
modulus of the ratio

$$
 \frac{\cosh(z_i-z_j)+\cos((\delta_i+\delta_j)/2)}
      {\cosh(z_i-z_j)-\cos((\delta_i-\delta_j)/2)}
$$

twice. This follows by multiplying the two cosh factors and
the two sinh factors separately. The script retains the
diagonal matter factors and the full classical action.
At $N=9$ it also checks the original double product. In
160-bit ball arithmetic at $N=1944$ the result satisfies

$$
 98507017 < 10^8\,
 \frac{\operatorname{Re}S_{\rm finite}}{F_{\rm grav}}
 <98507018 .
$$

Here $S_{\rm finite}$ is minus the logarithm of the integrand
at the prescribed eigenvalues, excluding the constant measure
and factorials. The [bounds](discrete.log) concern this evaluation
alone. They do not measure a partition function.

Run `python subject/physics/abjm/saddle.py` and
`python subject/physics/abjm/discrete.py` with SymPy and python-flint.
[The replay](saddle.log) checks both complex stationary equations,
the contour, the action, the gravitational normalization and both
limits. This calculation determines a saddle of the limiting
functional. Establishing dominance on the original integration
cycle and controlling the response of the finite-$N$ saddle near the endpoints would require
a further argument.
