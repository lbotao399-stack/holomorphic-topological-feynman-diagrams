# Integrating the flavour-vector stress

**[P+C]** Use the [rotation of the first sphere](flavour.md).
The unit-sphere averages are $\langle Y^2\rangle=1/3$ and
$\langle1-Y^2\rangle=2/3$. The internal angular integral on
$J_1J_2Z$ gives $32\pi^3$ per unit $y$.
Write $\mathcal I$ for the dimensionless Maxwell norm in
[the ten-dimensional stress tensor](vector.md). Including
all fields gives

$$
 \frac{\mathcal I}{32\pi^3}=\frac13\int_{-1}^1
       (\rho_{\rm Einstein}+\rho_{\rm NS}+\rho_{\rm RR})\,dy ,
$$

where the three radial densities include the factor three
from the angular average,

$$
\begin{aligned}
 \rho_{\rm Einstein}
    &=\frac{\mu_s}{16}(2w_1-C),\\
 \rho_{\rm NS}
    &=\frac{P_s}{4b^2}|\ell|^2+\frac{2\mu_s}{b^2w_1}|X|^2,\\
 \rho_{\rm RR}
    &=V(|zu|^2+|r_3|^2)+\frac{w_2}{w_1}|r_1|^2+
       \frac{w_1}{w_2}|r_2|^2\\
    &\quad+2b w_2(g_{yy}|c|^2+g_{\xi\xi}|j|^2).
\end{aligned}
\tag{1}
$$

Indeed the horizontal curvature term in the scalar curvature
is $-|k|^2 f_{\mu\nu}f^{\mu\nu}/(4b^2)$ with the indices
raised by the unit AdS metric. The external volume cancels
$b^{-2}$. Using $\alpha^2 e^{-2\Phi}b V=\mu_s/4$ and
$|k|^2=b w_1(1-Y^2)/4+g_{\xi\xi}Y^2$ gives the first line.
For the RR cross components, $4V/(bw_1g_{\xi\xi})=bw_2 g_{yy}$
and $4V/(bw_1g_{yy})=bw_2 g_{\xi\xi}$. Duality cancels the
democratic factor $1/2$ in each pair of RR squares.

## A derivative at arbitrary mass

The [scalar equation (3)](flavour.md) gives the following
identity, with $z=ip$ and conjugation $z\mapsto-z$,

$$
\begin{aligned}
 \rho_{\rm Einstein}+\rho_{\rm NS}+\rho_{\rm RR}
 =\frac{d}{dy}\bigg[&
 D(y)+\frac{\mu_s}{2}\operatorname{Re}(\ell\overline X)
 -\frac y2(1+s-2sy^2)|X|^2\\
 &-\frac{y\mu_s w_1}{8}\operatorname{Re}\ell
 +\frac{w_1}{8}(3-(1-s)y-3sy^4)\operatorname{Re}X\bigg] .
\end{aligned}
\tag{2}
$$

The rational part $D$ is fixed by $D(-1)=0$. Explicitly,

$$
\begin{aligned}
 \frac{120(1+s(y+y^2+y^3))^2}{(1+y)^2}D(y)
 ={}&15(4-y^2)\\
 &-s(10y^5-10y^4-104y^3-67y^2-122y-4)\\
 &-s^2 y(5y^6-3y^5+43y^4-66y^3-61y^2-82y-3)\\
 &+s^3 y^2(y^2+y+1)(9y^5-9y^4+13y^3-7y^2+y-6).
\end{aligned}
$$

To obtain (2), substitute the two-form (2) of
[the mode calculation](flavour.md) in (1). The $|\ell|^2$
coefficient becomes

$$
 \frac{w_1 w_2}{16}|1+zy^2|^2
 +V y^2 |z+b^{-2}|^2+\frac{P_s}{4b^2}=\frac{\mu_s}2 .
$$

Subtract the derivative of $\mu_s\operatorname{Re}(\ell\overline X)/2$.
The remaining mixed quadratic term has coefficient
$-y(1+s-2sy^2)$ on $\operatorname{Re}(\ell\overline X)$.
Subtracting the derivative of $-y(1+s-2sy^2)|X|^2/2$
removes all remaining quadratic terms. If the residual linear
part is $2\operatorname{Re}(A\ell+B X)$ and the coefficients
of $\ell,X$ in $\ell'$ are $L_1,L_2$, the primitive
$2\operatorname{Re}(f\ell+gX)$ requires

$$
 A=f'+L_1 f+g,\qquad B=g'+L_2 f,\qquad
 f=-\frac{y\mu_s w_1}{16},\quad
 g=\frac{w_1}{16}(3-(1-s)y-3sy^4).
$$

The constant term left over integrates to $D$. The
[replay](flavour.py) differentiates (2) and compares all
nine coefficients in $(1,\ell,X)$ and its complex conjugate.

At $y=-1$ the bracket in (2) vanishes. At $y=1$ the scalar
equals $(1-s)/(1+3s)$. Thus

$$
\begin{aligned}
 \frac{3\mathcal I}{32\pi^3}
 &=\frac{(5+3s)(s^2+54s+9)}{30(1+3s)^2}
    +\frac{(1-s)^3}{2(1+3s)^2}\\
 &=\frac{2(15+18s-s^2)}{15(1+3s)} .
\end{aligned}
$$

The two sphere rotations are exchanged by $y\mapsto-y$,
$\xi\mapsto-\xi$, $J_1\leftrightarrow J_2$. Their mixed
kinetic term vanishes by $SU(2)\times SU(2)$ invariance.
Each is also orthogonal to the singlet vector.

## Charge comparison

The [kinetic conversion](contact.md) at unit rotation gives

$$
 \frac{4\pi^2}{g_4^2F_{\rm grav}}
  =\frac{15}{2(5-s)}\frac{\mathcal I}{32\pi^3}.
$$

The [trial charge](response.md) $w$ rotates both doublets
with opposite signs. With $\tau$ in the current convention
of [Closset et al.](https://arxiv.org/abs/1205.4142),
$\tau_{ww}=16/g_4^2$. Combining with the [relative charge
$v$](contact.md),

$$
\begin{aligned}
 \frac{\pi^2\tau_{ww}}{2F_{\rm grav}}
 &=\frac{2(15+18s-s^2)}{3(1+3s)(5-s)},&
 \frac{\pi^2\tau_{vv}}{2F_{\rm grav}}
 &=\frac{10(1-s)^2}{(1+3s)(5-s)},\\
 \boxed{\displaystyle
 \frac{\pi^2}{2}(3\tau_{ww}-\tau_{vv})=4F_{\rm grav}},&
 &\tau_{wv}&=0 .
\end{aligned}
$$

At the ABJM end the two normalized responses both tend to
$2$. At the opposite end they tend to $4/3$ and $0$.
These bulk results reproduce the two real Hessians of the
continued large-rank branch. The matrix comparison still
requires dominance at signed physical levels and exchange
of the rank limit with charge differentiation.

Run `python subject/physics/abjm/flavour.py` with SymPy.
[Mode](flavour.md) · [Replay](flavour.py) · [Results](flavour.log)
