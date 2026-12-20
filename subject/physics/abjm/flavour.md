# The two flavour currents on massive $\mathbb{CP}^3$

**[P+C]** The metric rotations of the two spheres give equal
four-dimensional Maxwell couplings. For one Cartan generator
with doublet charges $\pm1/2$ the two-derivative result is

$$
 \boxed{\displaystyle
 \frac{4\pi^2}{g_4^2 F_{\rm grav}}
 =\frac{15+18s-s^2}{3(1+3s)(5-s)} ,\qquad 0<s<1 .}
$$

Here $s=x_+^4$ on the [symmetric AJTZ branch](periods.md).
The mode mixes the metric, the NS two-form and all RR strengths.
One scalar boundary problem suffices. Its endpoint values give
the [entire kinetic integral](flavour_norm.md).

## Gauging the sphere

Use the units, orientation and flux coefficients of the
[form-field vector](vector.md). On sphere one let
$Y=\cos\theta_1$ and $\sigma=\sin^2\theta_1\,d\varphi_1$.
For $\xi=da+A_2-A_1$ the lift $k$ of $\partial_{\varphi_1}$
preserving $\xi$ satisfies

$$
 \iota_k J_1=dY,\quad \iota_k \xi=Y,\quad
 d\sigma=2YJ_1,\quad *_1 dY=-\sigma,\quad
 \iota_k Z=\tfrac12 Y\,dy .
$$

The lift follows from $d\xi=J_2-J_1$ in the local gauge
$A_1=-Y\,d\varphi_1$. The [monopole harmonics](graviton.md)
at fibre frequency $1/2$ have left spin $1/2$ at the bottom
of the tower. This fixes the azimuthal normalization.

Covariantize the internal coframe by adding the contraction
with $k$ times the external potential $A$, with $f=dA$.
An invariant form $\eta$ acquires $A\wedge\iota_k\eta$ to
linear order. Its derivative is the covariantization of
$d\eta$ plus $f\wedge\iota_k\eta$. The external Hodge star
obeys $*_4\mathcal F=i\mathcal F$ for $\mathcal F=f-i*_4 f$.
In addition to the coframe change take the real parts of

$$
 \delta B=-U\mathcal F,\qquad
 \delta F_{\rm full}=\mathcal F R,\qquad
 \delta H=\mathcal F l,\qquad l=\iota_k B-dU .
$$

Here $H=dB$. In the gauge $B=F_2/F_0$ the background Page
two-form vanishes. With $\Omega=e^{-B}(R+U F)$ and
$\lambda(R_{2j})=(-1)^jR_{2j}$ the linear equations become

$$
\begin{aligned}
 R_4&=i*_6 R_2,\qquad R_6=-i*_6 R_0,\\
 d\Omega&=-\iota_k(e^{-B}F),\\
 i\,d(\alpha^2 e^{-2\Phi}*_6 l)&=[\lambda(R)F]_6 .
\end{aligned}
\tag{1}
$$

The coframe derivative of the background dual NS flux with
four external legs vanishes by external degree. The last
line then follows by the [NS variation](vector.md).
The field strengths with two external legs give zero
linear stress against background strengths with zero or
four. In the covariant frame the only new bracket of two
horizontal vectors is their curvature $-f$ times $k$.
In the mixed Ricci tensor the term with one external
derivative of this bracket is the Maxwell divergence times
the Killing covector divided by twice the external warp.
A term without that derivative has two antisymmetric
external indices and cannot enter a symmetric tensor or
a scalar. Equivalently at a point one can set $A=0$ and
its symmetric first derivative to zero by a fibre
diffeomorphism. This leaves the same divergence from the
second derivatives of the mixed metric. The dilaton is
invariant under $k$. Thus closed and co-closed $f$ suffices.

## Reduction to a scalar

Put $z=ip$ with $p=\psi_1$, $p^2=3s$, and write
$U=i uY$. For the radial unknown $X$ put

$$
 u=\frac{a_1}{z}+X,\qquad
 \ell=X'+\frac{a_1'-a_3/2}{z},\qquad
 l=-i(X\,dY+\ell Y\,dy).
$$

The coefficients $a_1,a_2,a_3$ are those of $pB$ on
$J_1,J_2,Z$ in [the flux formulas](vector.md). Primes
differentiate $y=x/x_+$. The RR strengths are

$$
\begin{aligned}
 R_0&=z uY,\\
 R_2/i&=Y(r_1J_1+r_2J_2+r_3 Z)+c\,dY\wedge\xi+j\,dy\wedge\sigma .
\end{aligned}
$$

With $b=e^{2A}/(4L^2)$, $C=C_{t,\psi}$ as in [the metric](periods.md),
the required two angular coefficients are

$$
\begin{aligned}
 c&=\frac{w_1}{8}(1+zy^2)-\frac y2(z+b^{-2})X,\\
 j&=\frac{y w_1}{4C}(z+b^{-2})-\frac{1+zy^2}{b^2 C}X .
\end{aligned}
$$

For $F_4/(-p)=(G_{12},G_{13},G_{23})$ and $F_6=K J_1J_2 Z$,
take

$$
\begin{aligned}
 r_2&=c-zG_{12}+a_2 X,\\
 r_3&=zu+\frac y2(z+b^{-2})(1+2\ell),\\
 r_1&=\frac{w_1}{w_2}r_2+\frac{w_1}{8}(1+zy^2)(1+2\ell).
\end{aligned}
\tag{2}
$$

The NS equation in (1), using $\Delta_{S^2}Y=-2Y$, is

$$
\begin{aligned}
 \left(\frac{P_s\ell}{4b^2}\right)'={}&
 \frac{2\mu_s}{b^2w_1}X+(K-zV)zu\\
 &+\left(zG_{23}+\frac{w_2}{w_1}a_1\right)r_1
  +\left(zG_{13}+\frac{w_1}{w_2}a_2\right)r_2
  +(zG_{12}+Va_3)r_3 .
\end{aligned}
\tag{3}
$$

Here $\mu_s=(1-y^2)(1-sy^2)$,
$P_s=(1-y^2)^2(3-s-2sy^2)/3$ and $V=b^2w_1w_2/16$.
All denominators in the equation for $X''$ are nonzero
in the open interval.

## Page equations

Write $P_{ij}=zG_{ij}+a_i a_j/z$ for the three background
Page four-form coefficients divided by $i$. The six-form
coefficient is

$$
 T=K+a_1G_{23}+a_2G_{13}+a_3G_{12}
       +2a_1a_2a_3/z^2 .
$$

The Page zero-form of the perturbation vanishes, and
$\Omega_2/i$ has the same expansion as $R_2/i$ with
$x_i=r_i-a_i u$ replacing $r_i$. The contraction of the
background **four-form** in (1) gives

$$
\begin{aligned}
 x_2-c&=-P_{12}, &x_3+2c'&=-P_{13},\\
 2x_1'-x_3-4j&=-P_{13}, &2x_2'+x_3&=-P_{23}.
\end{aligned}
\tag{4}
$$

These follow from $dZ=dy\wedge(J_2-J_1)/2$ and
$dY\wedge J_1=0$. For $-\Omega_4$ use the basis
$YJ_1J_2,YJ_1 Z,YJ_2 Z,dY\wedge\xi J_2,dy\wedge\sigma J_2$.
Its first three coefficients are $M_{12},M_{13},M_{23}$
of [the singlet calculation](vector.md), evaluated with
$x_i,r_i,u$ here in place of $x_i,r_i,U$ there.
With $g_{yy}g_{\xi\xi}=1/4$ and $g_{\xi\xi}=-b C/4$
the last two coefficients are

$$
 N=-\frac{b g_{\xi\xi} w_2}{2}j-\frac{a_2 c}{z},
 \qquad Q=-\frac{b g_{yy} w_2}{2}c-\frac{a_2 j}{z}.
$$

Indeed $dY\wedge\xi\wedge dy\wedge\sigma=-2(1-Y^2)J_1 Z$.
The contraction of the background **six-form** gives

$$
 M_{23}+2N'=T,\qquad
 2M_{12}'+M_{13}-M_{23}-4Q=T .
\tag{5}
$$

Insert (2), then replace $X'$ and $\ell'$ by their equations.
In each of (4)–(5) the three coefficients of $1,\ell,X$ vanish
in $\mathbb Q(y,z)$. The [replay](flavour.py) tests them before
imposing either endpoint condition.

## Smoothness and uniqueness

At an endpoint $y_0$ write $t=y-y_0$. Equation (3) has
the following indicial data.

| $y_0$ | required $X(y_0)$ | residue of the coefficient of $X'$ in $X''$ | double-pole coefficient of $X$ | roots |
|---|---|---|---|---|
| $-1$ | $0$ | $-2$ | $2$ | $-2,1$ |
| $1$ | $(1-s)/(1+3s)$ | $-1$ | $1$ | $-1,1$ |

After subtracting the displayed value of $X$ the source in
$X''$ is analytic. In particular its $t^{-1}$ coefficient
vanishes. At each end the slope is free and the recursion
at every higher degree is invertible. The regular singular
expansions converge locally.

The analytic branches give bounded $r_1/w_1,r_2/w_2,r_3,j$
and $c/t$. The norms of $dy,\xi$ have powers $1,-1$
in proper radius, and at $-1$ both $dY$ and $\sigma$ have
power $-1$. Hence $R_2$ is bounded. At $-1$, $u$ vanishes
at least linearly in $1+y$ and the product of squared Hopf
radius with $Y$ is a quadratic polynomial in the two local
complex coordinates. Thus $U$ is smooth. The Page equations
express $dR_2$ and $d*_6R_2$ as smooth sources plus terms
of order zero in $R_2$. In particular $d(B\Omega_2)$ uses
the prescribed $d\Omega_2$ and $dB\wedge\Omega_2$.
The boundary integral of a bounded
form over a shrinking normal three-sphere tends to zero.
The first-order elliptic system for $R_2$ with smooth
zeroth-order coefficients therefore holds weakly across
the pole. Elliptic regularity gives smoothness.

Two solutions smooth at both poles differ by a homogeneous
solution of [the form-field equations](vector.md). The
difference has closed Page two-form of zero period, since
it transforms in a triplet and the connected rotation group
acts trivially on cohomology. Positivity of the pairing
there forces zero difference. Consequently the free slope
at $-1$ has a nonzero coefficient on the singular branch at
$1$ in the homogeneous problem. Choosing it to cancel the
singular coefficient gives the unique smooth solution.

As $s$ tends to zero the regular limiting equation has
$X=(1+y)/2$ and $\ell=1/2$. This gives

$$
 (c,j)=\left(\frac{1-y^2}{4},\frac12\right),\qquad
 (zu,r_1,r_2,r_3)=\left(-\frac{1+y}{2},\frac{1+y}{2},0,\frac{y-1}{2}\right).
$$

The individual potential $U$ uses a Page gauge singular at
zero mass. All the displayed strengths have finite limits.

[Kinetic integral](flavour_norm.md) · [Replay](flavour.py) · [Results](flavour.log)
