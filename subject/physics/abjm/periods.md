# Analytic pole data and Page periods on the massive branch

**[P+C]** Combine the symmetric $\mathbb{CP}^3$ branch of
[Passias, Prins and Tomasiello](https://arxiv.org/abs/1805.03661)
(PPT) (4.52), (4.60), §4.3 with the conventions of
[Aharony, Jafferis, Tomasiello and Zaffaroni](https://arxiv.org/abs/1007.2451)
(AJTZ) (5.4)–(5.26), (A.12).
For $0<\psi_1^2<3$, where $\psi_1$ is the north derivative of
the spinor angle, the polar width and Page functions of AJTZ are

$$
\begin{aligned}
 w_0&=\frac{4(1-\psi_1^2/3)}{1+\psi_1^2},&
 f_0&=-\frac{\psi_1}{\sqrt{1+\psi_1^2}},\\
 f_4&=\frac{8\pi^2(1-\psi_1^2/3)}
                {\psi_1\sqrt{1+\psi_1^2}},&
 f_6&=\frac{64\pi^3\sqrt{1+\psi_1^2}}{3\psi_1^2}.
\end{aligned}
$$

Here $n_i^b=l^{i-1} f_i/g_s$ in the Page gauge of (5.22),
with $l=L/(2\pi l_s)$ as in [the four-cycle calculation](geometry.md).
The expressions follow the angular and length factors in the
equations. For example at $\psi_1=1$ these give
$f_4=8\sqrt{2}\pi^2/3$ and $f_6=64\sqrt{2}\pi^3/3$.
The vertical scales in AJTZ figure 4 do not give these values
in the displayed normalization.

## 1. From the double roots to the two smooth poles

Use $x$ for the PPT radial coordinate with north endpoint $x_+>0$.
Their parameters on the symmetric locus obey $\gamma_1=-\gamma_2$.
The PPT polynomial and sphere denominators are

$$
\begin{aligned}
 q(x)&=x^6+3(2\gamma_1\gamma_2-\beta)x^4+3x^2-\beta,\\
 u_i(x)&=12(1+2\gamma_i x-x^4),\qquad i=1,2 .
\end{aligned}
$$

Solving $q(x_+)=q'(x_+)=0$, choosing $u_1(x_+)=0$ and
$0<x_+<1$, gives

$$
\begin{aligned}
 \beta&=\frac{x_+^2(3-x_+^4)}{2},&
 \gamma_1&=-\frac{1-x_+^4}{2x_+},\\
 q(x)&=\frac{x_+^2}{2}
 \left(1-\frac{x^2}{x_+^2}\right)^2(2x_+^2 x^2+x_+^4-3).
\end{aligned}
$$

Here $\beta$ is a PPT parameter, distinct from the closed two-form
in AJTZ (5.21). The internal metric divided by the squared
unit-radius AdS warp has angular coefficients $w_i/4$ and
$-C_{t,\psi}/4$ in AJTZ. Comparing with (4.52) gives

$$
\begin{aligned}
 w_1&=\frac{4q'}{x u_1}
 =\frac{2(1+x/x_+)(1-x_+^2x^2)}
 {1+x_+^3x+x_+^2x^2+x_+ x^3},\qquad w_2(x)=w_1(-x),\\
 C_{t,\psi}
 &=\frac{4q}{xq'-4q}
 =-\frac{(1-x^2/x_+^2)(3-x_+^4-2x_+^2 x^2)}
              {3-x_+^4-x_+^2 x^2-x^4},\\
 \frac{e^{4A}}{16L^4}
 &=\frac{x^2-4xq/q'}{x_+^2}
 =\frac{3-x_+^4-x_+^2x^2-x^4}{3(1-x_+^2 x^2)} .
\end{aligned}
$$

The warp is in AJTZ units, $e^{A(0)}=2L$ at $t=0$.
Here $C_{t,\psi}=\cos^2(2t)\cos^2(2\psi)-1$.
The product of $1+C_{t,\psi}$ and the last line is
$x^2/x_+^2$. Equation (5.10) then fixes

$$
 \cos(2t)\sin(2\psi)=\psi_1\frac{x^2}{x_+^2}\sin(2t),
 \qquad
 \sin^2(2t)=\frac{-C_{t,\psi}}{1+\psi_1^2 x^4/x_+^4}.
$$

At the north pole $w_0=w_1(x_+)=4(1-x_+^4)/(1+3x_+^4)$.
Insert these functions in the $t^2$ coefficient of $w_1$,
AJTZ (5.14). With primes on the left now denoting $x$ derivatives,

$$
\begin{aligned}
 0&=\left.\frac{4w_1'}{(\sin^2(2t))'}\right|_{x_+}
       -(4+4\psi_1^2-2 w_0+2w_0\psi_1^2)\\
 &=\frac{16(\psi_1^2-3x_+^4)(x_+^4-1)}{(1+3x_+^4)^2}.
\end{aligned}
$$

Thus $\psi_1^2=3x_+^4$. Take $\cos(2t)$ with the sign of $x$,
and the signed $\sin(2\psi)$ fixed by the warp equation. The
equator extends smoothly since $\cos(2t)/x$ has finite positive
limit. The functions are regular throughout the branch. Indeed
$1+x_+^3x+x_+^2x^2+x_+x^3$ is strictly increasing and has
minimum $1-x_+^4$. For $0\le x<x_+$ all factors in

$$
 \sin^2(2t)=
 \frac{x_+^2-x^2}{3-x_+^4-x_+^2 x^2-x^4}
 \frac{3-x_+^4-2x_+^2 x^2}{x_+^2(1+3x^4)}
$$

are positive. Each ratio decreases in $x^2$, since the first
derivative in $x^2$ has numerator
$-3(1-x_+^4)-(x_+^2-x^2)^2$. Reflection covers the other half.
The period $4\pi$ of $a$ makes both double-root endpoints smooth.

Substituting in all three equations (5.6) gives zero residuals.
The [symbolic calculation](geometry.py) uses $d/d\cos(2t)$ and
cross-multiplies before checking the rational identities. It
also compares the dilaton and radial metric to (4.52). The
oriented fibre area in AJTZ (5.12) becomes

$$
 \frac{i}{2}z\wedge\overline z
 =-\frac{L^2}{2 x_+}\,dx\wedge(da+A_2-A_1).
$$

Here $z$ is their complex one-form. The sign follows from $x$
decreasing from $x_+$ to $-x_+$.

## 2. Six-form with the full Page shift

For $B_0=F_2/F_0$ the six-form is

$$
 \widetilde F_6=F_6-\frac{F_2\wedge F_4}{F_0}
             +\frac{F_2\wedge F_2\wedge F_2}{3F_0^2}.
$$

Use the ordered two-forms
$J_1,J_2,dx\wedge(da+A_2-A_1)/x_+$, in that order.
Below, a triple lists the coefficients of a two-form and the
four-form uses the pairs $(1,2),(3,1),(3,2)$. Inserting
(5.12), (A.12) gives

$$
\begin{aligned}
 \frac{\psi_1 B_0}{L^2}
 &\longleftrightarrow
 \left(
 -\frac{x_+(2C_{t,\psi}+w_1)}{4x},\
  \frac{x_+(2C_{t,\psi}+w_2)}{4x},\
  \frac{x_+^2(1+C_{t,\psi})}{2x^2}
  \left(3+\frac{2C_{t,\psi}(w_1+w_2)}{w_1w_2}\right)
 \right),\\
 \frac{F_4}{F_0L^4}
 &\longleftrightarrow
 \left(
 \frac{x^2(2C_{t,\psi}(w_1+w_2)+w_1w_2)}
 {16x_+^2(1+C_{t,\psi})},\
 \frac{xw_1(2C_{t,\psi}+3w_2)}{8x_+w_2},\
 -\frac{xw_2(2C_{t,\psi}+3w_1)}{8x_+w_1}
 \right),\\
 \frac{\psi_1 F_6}{F_0 L^6}
 &\longleftrightarrow \frac{3w_1w_2}{32}.
\end{aligned}
$$

The apparent poles in this representation are evaluated by
continuity. Exterior multiplication uses commuting degree-two
forms with squares zero. Put the results over the common
denominator $(3-x_+^4-x_+^2x^2-x^4)^4$. The following
antiderivative also gives a direct differentiation check.
Write the pullback of $g_s\sqrt{1+\psi_1^2}\widetilde F_6/L^5$
as $d\mathcal P\wedge da\wedge J_1\wedge J_2$. Then

$$
\begin{aligned}
 \frac{4x_+}{x}\mathcal P={}&-1
 -\frac{2x_+^2(1+x_+^4)x^2-11x_+^4-2}
 {x_+^4(3-x_+^4-x_+^2x^2-x^4)}\\
 &-\frac{3((x_+^8-4x_+^4-4)x^2/x_+^2-4x_+^4+5)}
 {(3-x_+^4-x_+^2x^2-x^4)^2}\\
 &-\frac{3((x_+^{12}-6x_+^8-12x_+^4-1)x^2/x_+^2
          -6x_+^8+15x_+^4+9)}
 {x_+^4(3-x_+^4-x_+^2x^2-x^4)^3}.
\end{aligned}
$$

The endpoint difference and period are

$$
\begin{aligned}
 \mathcal P(-x_+)-\mathcal P(x_+)
 &=\frac{1+3x_+^4}{9x_+^4},\\
 f_6&=\frac{(4\pi)^3}{\sqrt{1+\psi_1^2}}
      \frac{1+3x_+^4}{9x_+^4}.
\end{aligned}
$$

For a separate check of $f_4$, the coefficient of
$dx\wedge da\wedge J_1$ on the diagonal in
$\widetilde F_4/(F_0 L^4)$ is the $x$ derivative of

$$
 \frac{(x/x_+)(1-x_+^4)(1-x_+^2x^2)}
 {2x_+^4(3-x_+^4-x_+^2x^2-x^4)} .
$$

This recovers [the solution-independent primitive](geometry.md).
The full four-form also passes $d\widetilde F_4=0$ before
restriction to the cycle.

## 3. Flux inversion

The combination $\rho$ used in AJTZ (5.26) is now elementary,

$$
\begin{aligned}
 \rho&=\frac{(n_2^2-2n_0 n_4)^3}
 {(n_2^3+3n_0^2 n_6-3 n_0 n_2 n_4)^2}
 =-\frac{8 f_4^3}{9f_6^2 f_0}
 =\frac{(1-x_+^4)^3}{(1+3x_+^4)^2},\\
 \frac{d\rho}{d(x_+^4)}
 &=-\frac{3(1-x_+^4)^2(x_+^4+3)}{(1+3x_+^4)^3}.
\end{aligned}
$$

Both integer combinations are invariant under the triangular
shift in (5.22). For $0<\rho<1$ there is exactly one $x_+$
in $(0,1)$. The signed periods also require $n_0\psi_1<0$,
$n_2^2-2n_0n_4>0$ and $n_2^3+3n_0^2n_6-3n_0n_2n_4>0$ in the
orientation above. The remaining parameters follow without
a shooting problem,

$$
 l^4=\frac{3x_+^4(n_2^2-2n_0n_4)}
           {16\pi^2 n_0^2(1-x_+^4)},\qquad
 g_s^{-2}=\frac{n_0^2l^2(1+3x_+^4)}{3x_+^4}.
$$

Run `python subject/physics/abjm/geometry.py` with SymPy.
The [output](geometry.log) uses the local variable `h` for
$x_+^4$ in the script.
