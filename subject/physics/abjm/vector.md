# The massless form-field vector on massive $\mathbb{CP}^3$

**[P+C]** In two-derivative massive IIA the [symmetric AJTZ
solution](periods.md) admits one massless vector from the form
fields at fixed metric and dilaton. The Ramond–Ramond (RR)
perturbation alone would source the external NS two-form.
Solving both equations gives the kinetic coefficient and
[the relative-charge response](contact.md).

## Units and equations

Take $y=x/x_+$ and $s=x_+^4\in(0,1)$. The signed slope
$p=\psi_1$ satisfies $p^2=3s$. Write $\alpha=g_s\sqrt{1+p^2}$.
In the internal calculation remove $L^2$ from the metric and
$B$, and $L^{j-1}/\alpha$ from every degree-$j$ RR strength,
including external legs. Thus $F_0=-p$. The dimensionless
AdS warp is $b=e^{2A}/(4L^2)$, and $g_6$ denotes the internal
string metric in these units. Its volume is $V J_1J_2Z$, where

$$
 Z=-\tfrac12 dy\wedge(da+A_2-A_1),\qquad
 V=\frac{b^2 w_1 w_2}{16},\qquad
 b^2=\frac{3-s(1+y^2+y^4)}{3(1-s y^2)} .
$$

Here $J_i=dA_i$ are the unit sphere areas. Juxtaposition of
forms means exterior product. Use the [period calculation](periods.md)
for $w_i,C_{t,\psi}$ and the internal RR polyform $F$.
The gauge for now is $B=F_2/F_0$.

Use the string-frame kinetic terms of
[Bergshoeff et al. (2.4)–(2.11)](https://arxiv.org/abs/hep-th/0103233),
with relative coefficients $-e^{-2\Phi}/2$ on $|dB|^2$
and $-1/4$ on each democratic RR square. For the duality
sign use the same ten-dimensional orientation as in the
[string calculation](strings.md), with external four-form
$-(*_6 F_6)\,\mathrm{vol}_4$ in the warped orthonormal frame.
Equivalently the full strength obeys $F_{\rm full}=*_{10}\lambda(F_{\rm full})$
where $\lambda$ multiplies a degree-$2j$ form by $(-1)^j$.
This specifies the star sign separately from (2.16) of the
pseudo-action reference.

Let $f$ be a real closed and co-closed Maxwell two-form on
unit Lorentzian $\mathrm{AdS}_4$ and $\mathcal F=f-i*_4 f$,
so $*_4\mathcal F=i\mathcal F$. Take the real part of

$$
 \delta B=-U\,\mathcal F,\qquad
 \delta F_{\rm full}=\mathcal F\,R .
$$

Here $U$ is an internal complex function and $R$ an even
internal polyform. Stars on two external legs are independent
of $b$. The full linearized system for this ansatz is

$$
\begin{aligned}
 R_4&=i*_6 R_2,\qquad R_6=-i*_6 R_0,\\
 \Omega&=e^{-B}(R+UF),\qquad d\Omega=0,\\
 -i\,d(\alpha^2e^{-2\Phi}*_6 dU)&=[\lambda(R)F]_6 .
\end{aligned}
\tag{1}
$$

The subscript on square brackets extracts internal degree.
The middle line is the Page Bianchi identity. For the last
line vary $B$ at fixed Page strengths, so a test variation
contributes $\delta B\wedge F_{\rm full}$ to the RR strength.
Before linearization the NS equation in physical units reads

$$
 d(e^{-2\Phi}*_{10}dB)=
 \tfrac12\sum_{\substack{j=2,4,6,8,10\\\mathrm{RR\ degrees}}}
   F_{{\rm full},j-2}*_{10}F_{{\rm full},j}.
$$

Inserting the fluctuation in the first or second factor gives
the same coefficient of $\mathcal F$ by duality. Explicitly it
is $R_0 F_6-R_2 F_4+R_4 F_2-R_6 F_0$.
Restoring the common RR units yields the $\alpha^2$ on the left
of (1). The other components vanish by external degree or
the Maxwell equations. In the metric and dilaton equations
a background with zero or four external legs cannot contract
linearly with a perturbation with two external legs, even
leaving one index free on each factor.

## Solution

The closed zero-form $\Omega_0=R_0-pU$ is constant. The
freedom to shift $U$ by a constant changes $\delta B$ locally
by a gauge transformation. Use it to set $\Omega_0=0$.

In terms of $P_s$ and $\mu_s$ from the [spin-two equation](graviton.md)
the radial flux coefficient is

$$
 \alpha^2 e^{-2\Phi}b V=\frac{\mu_s}{4},\qquad
 \alpha^2 e^{-2\Phi}V g_6^{yy}=\frac{P_s}{4b^2}.
$$

The solution, with the electric period left to be restored
below, is

$$
\begin{aligned}
 U&=\frac{2(1-s)}{(1+ip)(1-sy^2)},\\
 X&=\frac{(1-s)y}{1+ip}
      \left(\frac{ip}{1-sy^2}+\frac{1}{b^2(1-sy^2)}\right),\\
 \Omega_2&=(1+X)J_1+(1-X)J_2+2 X' Z,\\
 R_0&=pU,\qquad R_2=\Omega_2-U F_2 .
\end{aligned}
\tag{2}
$$

The two-form is closed since $dZ=dy\wedge(J_2-J_1)/2$.
At $y=1$ one has $X=1$, while at $y=-1$ one has $X=-1$.
To see smoothness near the north pole write
$\Omega_2=2J_1+d[(1-X)(da+A_2-A_1)]$. The coefficient
vanishes to second order in proper radius, cancelling the
Hopf connection singularity. Reflect for the south pole.
The coefficients are analytic in the squared radius. This
also proves smoothness of $R$ by (1).

Here are the remaining two differential checks explicitly.
Write $pB=(a_1,a_2,a_3)$ and $R_2=(r_1,r_2,r_3)$ in the
ordered forms $J_1,J_2,Z$, using indices for these three
coefficients only. In order $J_1 J_2,J_1 Z,J_2 Z$ write
$F_4/(-p)=(G_{12},G_{13},G_{23})$, and put
$F_6=K J_1J_2 Z$. The [flux formulas](periods.md) give,
with $C=C_{t,\psi}$,

$$
\begin{aligned}
 a_1&=-\frac{2C+w_1}{4y},\qquad
 a_2=\frac{2C+w_2}{4y},\\
 a_3&=-\frac{1+C}{y^2}
       \left(3+\frac{2C}{w_1}+\frac{2C}{w_2}\right),\\
 G_{12}&=V\left(1+\frac{2C}{w_1}+\frac{2C}{w_2}\right),\\
 G_{13}&=-\frac{y w_1}{4}\left(3+\frac{2C}{w_2}\right),\qquad
 G_{23}=\frac{y w_2}{4}\left(3+\frac{2C}{w_1}\right),\qquad
 K=\frac{3w_1w_2}{16}.
\end{aligned}
$$

Put $z=ip$ for the following rational expressions. Write
$x_1=1+X,x_2=1-X,x_3=2X'$, so $r_j=x_j+U a_j$.
The four-form $\Omega_4=i*_6 R_2+UF_4-B\Omega_2$
has coefficients $iM_{12},iM_{13},iM_{23}$, with

$$
\begin{aligned}
 M_{12}&=V r_3-\frac{a_1 x_2+a_2 x_1}{z}+zUG_{12},\\
 M_{13}&=\frac{w_1}{w_2}r_2-\frac{a_1 x_3+a_3 x_1}{z}+zUG_{13},\\
 M_{23}&=\frac{w_2}{w_1}r_1-\frac{a_2 x_3+a_3 x_2}{z}+zUG_{23}.
\end{aligned}
$$

Substitution of (2) gives the identities

$$
\begin{aligned}
 M_{12}'&=\frac{M_{23}-M_{13}}2,\\
 \left(\frac{P_s U'}{4b^2}\right)'
 &=z(UK+r_1G_{23}+r_2G_{13}+r_3G_{12})-z^2 VU\\
 &\quad+ V r_3 a_3+\frac{w_1}{w_2}r_2 a_2+
                   \frac{w_2}{w_1}r_1 a_1 .
\end{aligned}
$$

These are precisely closure and the last line of (1). The
[replay](vector.py) clears both residuals in $\mathbb Q(y,z)$.
The source in the second identity is nonzero.

## Periods and uniqueness

The electric period on the polar sphere is $8\pi$.
As in [the Page integration](geometry.md), the diagonal
sphere swept over the fibre represents twice the four-cycle.
Using $Z=-dy\wedge(da+A_2-A_1)/2$, one obtains

$$
 \int_{\mathbb{CP}^2}\Omega_4
 =4\pi^2 i\int_{-1}^1(M_{13}+M_{23})\,dy
 =4\pi^2 i\frac{8(2z^2+3z+3)}{3z(z+1)} .
 \tag{3}
$$

Indeed a primitive of $M_{13}+M_{23}$ is

$$
 \frac{2y}{9b^2(1-sy^2)}
 \left[\frac{2z^4+z^3+15z^2+18z+18}{z(z+1)}
       +y^2z(z+3)+y^4z^2\right].
$$

The dimensionless coefficient in the Maxwell stress tensor is

$$
 \mathcal I=
 \int_{M_6}\left[\tfrac12 R *_6\overline R+
       \alpha^2e^{-2\Phi}dU *_6d\overline U\right]_6
 =\frac1{2i}\int_{M_6}[\lambda(\Omega)\overline\Omega]_6.
 \tag{4}
$$

To verify this, the two $B$ exponentials cancel in the pairing.
The term quadratic in $F$ vanishes by antisymmetry. Duality
gives $[\lambda(R)\overline R]_6=i[R *_6\overline R]_6$.
The cross terms are
$\overline U[\lambda(R)F]_6-U[\lambda(\overline R)F]_6$.
By (1), integration by parts gives exactly $2i$ times the
NS contribution. The factor $1/2$ on the RR kinetic term
comes from the democratic pseudo-action. Use its stress tensor
before imposing duality. Direct substitution of a self-dual
strength in the pseudo-action would lose the kinetic term.

Since $\Omega_0=0$, the last integral uses only degrees two
and four. Equations (3)–(4) give

$$
 \boxed{\displaystyle
 \mathcal I=8\pi\,\operatorname{Im}\int_{\mathbb{CP}^2}\Omega_4
            =\frac{512\pi^3 p^2}{3(1+p^2)} .}
$$

The [calculation](vector.py) also integrates the first expression
of (4) directly by differentiating the real part of the primitive
in (3) plus $2\overline X M_{12}+\overline U P_s U'/(4b^2)$.

For any two smooth solutions of (1) with equal electric period
and $\Omega_0=0$, the difference has exact Page two-form since
$H^2(\mathbb{CP}^3;\mathbb C)$ has dimension one. Its pairing
in (4) vanishes by closure. Positivity forces $R=0,dU=0$,
then $pU=0$. This establishes uniqueness within (1) even
without assuming invariant angular dependence. One complex
solution with its conjugate describes the two helicities of
one real Maxwell field.

[Current and contact term](contact.md) · [Exact checks](vector.log)
