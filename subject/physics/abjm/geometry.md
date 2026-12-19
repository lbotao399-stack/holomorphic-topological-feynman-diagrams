# The massive IIA four-cycle and the D2 mass

**[P+C]** Use the $\mathcal N=2$ warped $\mathrm{AdS}_4$
solution of [Aharony, Jafferis, Tomasiello and Zaffaroni](https://arxiv.org/abs/1007.2451)
(AJTZ), §5 and Appendix A. The multiplier evaluated numerically
after (5.42) is exactly one. This first calculation needs only
the first-order system and the polar data. A second calculation
uses the analytic family of [Passias, Prins and Tomasiello](https://arxiv.org/abs/1805.03661)
(PPT) to evaluate both Page periods and the
[sphere free energy](free_energy.md).

## 1. An exact differential in the AJTZ variables

The two unit spheres have area forms $J_i=dA_i$ with integral
$4\pi$. The fibre angle $a$ has period $4\pi$, and $0 \le t \le \pi/2$ runs from north to south. Use the width functions
$w_i=4e^{2B_i-2A}$ of (5.5), the spinor angle $\psi$, and
$C_{t,\psi}=\cos^2(2t)\cos^2(2\psi)-1$. The Ramond–Ramond
fluxes are $F_0,F_2,F_4,F_6$. In the gauge $B_0=F_2/F_0$ of
(5.20), the Page form is $\widetilde F=e^{-B_0}F$. In particular

$$
 \widetilde F_4=F_4-\frac{F_2\wedge F_2}{2F_0}.
$$

On the representative of twice the four-cycle after (5.23),
the two spheres are identified, with $J_1=J_2$ on pullback.
The $J_1\wedge J_2$ term drops out. In the coefficient notation
of (5.12) and (A.12), the pullback is

$$
\begin{aligned}
 \widetilde F_4\big|_{\rm diag}
 &=
 \frac{\epsilon\Gamma}{16\sqrt{2}}
 \left[
 e^{2B_1}\widetilde k_4+e^{2B_2}\widetilde g_4
 -\frac{\widetilde k_2}{F_0}
   (e^{2B_1}k_2+e^{2B_2}g_2)
 \right]dt\wedge da\wedge J_1 .
\end{aligned}
$$

Here $\epsilon,\Gamma$ are the radial and fibre coefficients of
(5.4), and $k_2(t)$ in this equation is a flux coefficient.
Use $c$ for the integration constant of (5.10). That equation
gives $ce^{-4A}/F_0=-\sin(4t)\cos^2(2\psi)/(4\sin(2\psi))$.
Inserting (A.12), the square bracket becomes

$$
 \frac{ce^{-2A}(w_1-w_2)}{8}
 \left(3+\frac{2C_{t,\psi}(w_1+w_2)}{w_1 w_2}\right)
 \frac{-C_{t,\psi}}{\sin(2t)\sin(2\psi)\cos(2\psi)} .
$$

The metric equations (5.8)–(5.9) give

$$
 \frac{\epsilon\Gamma}{16\sqrt{2}e^{2A}}
 =\frac{\cos(2\psi)}{8\sin(2t)}
  \left(1-\sin(2t)\cos(2t)\cot(2\psi)\,\psi'\right),
$$

where the prime denotes $d/dt$. Substitution of the first
equation of (5.6) reduces the parenthesis to

$$
 \frac{-2C_{t,\psi}w_1w_2}
 {C_{t,\psi}(w_1+w_2)\cos^2(2\psi)+2w_1w_2}.
$$

The difference of the other two equations gives

$$
 (w_1-w_2)'=
 \frac{4 C_{t,\psi}(w_1-w_2)}{\sin(4t)}
 \frac{w_1w_2-2\sin^2(2\psi)(w_1+w_2)}
 {C_{t,\psi}(w_1+w_2)\cos^2(2\psi)+2w_1w_2}.
$$

Differentiating the expression below and using these identities gives

$$
\boxed{\displaystyle
 \widetilde F_4\big|_{\rm diag}
 =\frac{c}{64}\,d\left[
 \frac{\cos(2t) C_{t,\psi}(w_1-w_2)}
      {\sin(2t)\sin(2\psi)}\right]\wedge da\wedge J_1 .}
$$

The [symbolic derivative](geometry.py) checks this rational
identity before any choice of solution. The equator is regular
by (5.10) with finite nonzero warp factor. The primitive is
used on the open interval and evaluated by limits at its ends.

## 2. Endpoint factors and orientation

At the north pole let $w_0=w_1(0)$ and $\psi_1=\psi'(0)\ne0$.
The polar equations give

$$
 \lim_{t\to0}\frac{\sin(2\psi)}{\sin(2t)}=\psi_1,\qquad
 \lim_{t\to0}\frac{C_{t,\psi}}{\sin^2(2t)}=-(1+\psi_1^2).
$$

The primitive in square brackets has north value
$-w_0(1+\psi_1^2)/\psi_1$. Under the reflection stated after
(5.15), $\psi(\pi/2-t)=-\psi(t)$ and $w_1,w_2$ exchange.
The south value is the negative of the north value.
In particular the south expansion in the inward coordinate
$\pi/2-t$ has signed slope $-\psi_1$. The equality of slopes
in the prose after (5.15) can only hold for their magnitudes.
The sign is also forced by positivity of $e^{4A}$ in (5.10).

Use $2L=e^{A(0)}$, $g_s=e^{\Phi(0)}$, $l=L/(2\pi l_s)$ with
string length $l_s$, and $c=8L^3/(g_s\sqrt{1+\psi_1^2})$.
The fundamental Page period $n_4^b$ in (5.22) is

$$
\begin{aligned}
 n_4^b
 &=\frac{1}{2(2\pi l_s)^3}\frac{c}{64}(4\pi)^2
     \frac{2w_0(1+\psi_1^2)}{\psi_1}
 =\frac{l^3}{g_s}f_4(\psi_1),\\
 f_4(\psi_1)
 &=2\pi^2 w_0\frac{\sqrt{1+\psi_1^2}}{\psi_1}.
\end{aligned}
$$

Thus the factor multiplying $n_2^2/2-n_0n_4$ in (5.42) is one
on the plotted branch $\psi_1>0$. With the opposite orientation
use the absolute period in the mass. Indeed the Page integers
$n_i$ in the shifted $B$-field have $b=-n_2/n_0$, so

$$
 n_4^b=n_4+b n_2+\frac{b^2}{2}n_0
 =n_4-\frac{n_2^2}{2n_0},\qquad
 -n_0 n_4^b=\frac{n_2^2}{2}-n_0n_4 .
$$

## 3. What the mass measures

At the north pole, $e^{2B_1}=L^2w_0$. With the supersymmetric
flux of AJTZ Appendix B.2, the Dirac–Born–Infeld mass of
$r$ wrapped branes satisfies

$$
\begin{aligned}
 m_r L
 &=\frac{4\pi r L}{(2\pi)^2 g_s l_s^3}
   \frac{L^2 w_0}{4}
   \sqrt{1+\frac{1}{\psi_1^2}}
 =r\,|n_4^b|,\\
 m_{|n_0|}L&=\frac{n_2^2}{2}-n_0n_4 .
\end{aligned}
$$

The last equality uses $n_0=-\psi_1/(l g_s\sqrt{1+\psi_1^2})$,
so $n_0n_4^b<0$. For a smooth stack solving (5.39) the
[projective connection](massive.md) requires $n_0\mid n_2$.
Without that condition the formula evaluates the local mass
density integrated with the specified flux, without proving
existence of a brane.

For equal ranks, $n_4=0$, take the positive integer $n_0$ and
$n_2=n_0\ell$ with $\ell>0$. A single wrapped brane has
$m_1L=n_0\ell^2/2$. The [lowest index exponent](massive.md)
at topological charges $(\ell,\ell+1)$ differs by

$$
 1+\frac{n_0\ell(\ell+1)}{2}-m_1 L
 =1+\frac{n_2}{2}.
$$

The two quantities have identical quadratic terms. The
classical brane action alone does not give the entire index exponent.
For the independent evaluation of the background see
[the analytic solution and six-form](periods.md).
