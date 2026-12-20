# The classical string from a pole to the equator

**[P+C]** Fix the internal angles along a meridian. A unique
straight-string profile, up to a dilation, leaves a
[supersymmetric pole](strings.md) at the AdS boundary and
tends to the nonsupersymmetric equator in the interior. It
minimizes the real classical area with its fixed cutoff data.
No choice of microscopic line coupling is needed for this
geometric statement.

## Boundary conditions and equations

Use Poincaré depth $z>0$, the squared radius $H=e^{2A}/4$,
and the radial distance $u$ from the pole in the metric divided
by $H$. Let $u_*$ be its value at the equator. For $0<u<u_*$
write $F=-d\log H/du>0$. The action per unit boundary time
with the fundamental tension removed is

$$
 \int\frac{H(u)}{z^2}\sqrt{1+z^2(\partial_z u)^2}\,dz .
$$

No angular equation is sourced since the radial coefficient
is independent of angle and the NS field is internal. With
$v=z\partial_z u$ and reversed time $\tau=\log(z_0/z)$ for
an arbitrary scale $z_0$, the Euler equation becomes

$$
 \frac{du}{d\tau}=-v,\qquad
 \frac{dv}{d\tau}=(1+v^2)(F-v).
 \tag{1}
$$

By the [equatorial Hessian](strings.md), the derivative of $F$
at $u_*$ is $-s(2-s)/3$ with $s=x_+^4$. There is one positive
eigenvalue $\nu$ of the linearization,

$$
 \nu(\nu+1)=\frac{s(2-s)}3,\qquad \nu>0 .
$$

Take the unstable branch going to smaller $u$. Then
$v/(u_*-u)\to\nu$ as $\tau\to-\infty$, and
$z^\nu(u_*-u)$ tends to a strictly positive constant. Local
existence and uniqueness up to translation follow from the
one-dimensional unstable manifold of this hyperbolic fixed point.

## No overshoot

For the [radial coordinate](periods.md) $y=x/x_+$ on the north
half, put $t=1-y^2$, $h=(1-s)/(1-s+s t)$. The metric gives

$$
 \frac{dt}{du}=2\sqrt{(1-t)t(2+h)/3},\qquad
 F=\sqrt{\frac{(1-t)t(2+h)}3}\,
       \frac{1-h^2}{3-(1-h)t}.
$$

The open region $0<v<\sqrt{t/3}$ is invariant in increasing
$\tau$. At zero velocity this follows from $F>0$. At the
upper edge let $B=\sqrt{t/3}$. Then

$$
 \frac FB+\frac{dB}{du}
 \le\frac{\sqrt{2+h}}3(2-h^2)<1 .
$$

Indeed $3\sqrt{1-t}\le3-(1-h)t$ by squaring, and

$$
 9-(2+h)(2-h^2)^2
 =(1-2h)^2+4h^2+h^3(4-2h-h^2)>0 .
$$

Consequently $d(v-B)/d\tau=(1+B^2)(F-B)+B\,dB/du<0$
on that edge. The branch starts inside this region. Also
$d\sqrt t/du\le1$, so $v<u/\sqrt3$ and $u=0$ cannot be
reached at finite $\tau$. As $\tau$ increases, $u$ decreases
to a limit. The bounded derivative and finite integral of
$v$ imply $v\to0$, and (1) then forces $F\to0$. The only
possible limit is the pole.

At the pole the [quartic coefficient](strings.md) gives

$$
 \lim_{u\to0}\frac{F}{u^3}=\frac{2s}{3(1-s)} .
$$

To control the velocity, $w=v/u$ obeys
$dw/d\tau=(1+v^2)F/u-(1+v^2-w)w$.
The damping is bounded below by $1-1/\sqrt3$, hence $w\to0$.
Now

$$
 \frac{d}{d\tau}\frac{v}{u^3}
 =(1+v^2)\frac{F}{u^3}
 -(1+v^2-3w)\frac{v}{u^3}.
$$

The damping tends to one, so $v/u^3$ tends to the same
limit as $F/u^3$. Integrating $d(u^{-2})/d\tau=2v/u^3$
yields the logarithmic boundary law

$$
 \boxed{\displaystyle
 \lim_{z\to0^+}u(z)^2\log\frac{z_0}{z}
     =\frac{3(1-s)}{4s}.}
$$

## Global area bound

Since $u$ is strictly monotone, use the velocity of this
orbit as a function $v(u)$ and set $G=H/\sqrt{1+v^2}$.
Equation (1) gives

$$
 \frac{dG}{du}=-vG,\qquad
 G^2+\left(\frac{dG}{du}\right)^2=H^2,\qquad
 \frac{dG}{d\log z}=-v^2G .
$$

Reflect $G$ across the equator. Its derivative vanishes there
and at both poles, giving a single continuously differentiable
function on the internal space. In particular $G$ decreases
on the profile from $L^2$ to $L^2\sqrt{1-s/3}$.

For any Euclidean graph over the straight plane with boundary
time $\tau_E$ and depth $z$, the real area density obeys

$$
 \sqrt{\det g_{\rm ind}}
 \ge\frac{H}{z^2}\sqrt{1+z^2(\partial_z u)^2}
 \ge\frac{G-z\,G'(u)\partial_z u}{z^2}
 =-\partial_z\frac{G}{z}.
$$

The first inequality drops positive terms in the Gram determinant,
including all other internal motion. The second is Cauchy–Schwarz.
Equivalently the exact two-form $d[(G/z)d\tau_E]$ has unit
comass, since $G^2+(G')^2=H^2$. It bounds the area on any
oriented tangent plane. The internal Euclidean $B$ coupling is
imaginary. For the given graph the two inequalities saturate
precisely for fixed angles and $z\partial_z u=v(u)$, with no
time dependence. At depth cutoff $\epsilon$ and fixed value
$u(\epsilon)$ the minimum per unit time is therefore

$$
 \frac{G(u(\epsilon))}{2\pi l_s^2\,\epsilon}
$$

including the tension. The term at infinite depth vanishes.
This is a classical worldsheet interpolation. Identifying its
boundary parameter with a particular deformation of the quiver
Wilson line remains open.

[Symbolic checks](worldsheet.py) · [Output](worldsheet.log)
