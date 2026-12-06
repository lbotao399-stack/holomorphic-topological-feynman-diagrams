# Two parallel Wilson lines at finite separation

Take $x$ as the common oriented line coordinate and $r=(y,\Re z,\Im z)$ as the three normal coordinates. Put the first line at $r=0$ and the second at $d=(b,\Re a,\Im a)\ne0$. In the notation of Costello–Witten–Yamazaki (5.4)–(5.7), pair $dz\wedge P'(y,z)\wedge P'(y-b,z-a)$ against the external $A_x$. We give the coefficient per unit common line length, removing $\hbar$ and the ordered color $t^A\otimes t^B f_{ABC}$ of the external leg. The source's factor $\mathrm i/(2\pi)$ is included. [Source, §5.2](https://arxiv.org/abs/1709.09993)

## Transverse Fourier response

The line integral of the propagator is $P'(y,z)=(2\bar z\,dy-y\,d\bar z)/(4|r|^3)$. Using $dz\wedge d\bar z=-2\mathrm i\,d^2z$, the resulting scalar on the wave $e^{\mathrm i p\cdot r}$ for real $p=(p_y,p_1,p_2)$ is

$$
-\frac1{8\pi}\int_{\mathbb R^3}
 \frac{(b\bar z-y\bar a)e^{\mathrm i p\cdot r}}{|r|^3|r-d|^3}\,d^3r .
$$

The numerator vanishes at each of the two potential singular points, leaving integrable inverse-square bounds. It grows at most linearly at infinity. In the Feynman parameter $0<u<1$ translate $r\mapsto r+ud$ in the integral. The numerator is unchanged. The denominator becomes $(|r|^2+m^2)^3$ with $m=|d|\sqrt{u(1-u)}$ and parameter measure $(8/\pi)\sqrt{u(1-u)}\,du$. In the translated coordinates the needed transforms are

$$
\begin{aligned}
\int_{\mathbb R^3}\frac{e^{\mathrm i p\cdot r}}{(|r|^2+m^2)^3}\,d^3r
 &=\frac{\pi^2}{4m^3}(1+m|p|)e^{-m|p|},\\
\int_{\mathbb R^3}\frac{r_\mu e^{\mathrm i p\cdot r}}{(|r|^2+m^2)^3}\,d^3r
 &=\frac{\mathrm i\pi^2 p_\mu}{4m}e^{-m|p|}.
\end{aligned}
$$

Here $\mu$ is a coordinate in the supplied Euclidean metric. The radial sine integral for $(|r|^2+m^2)^{-1}$ gives $2\pi^2e^{-m|p|}/|p|$ for $p\ne0$, by the residue at $\mathrm i m$. Differentiating twice in $m^2$, with the factor $1/2$, gives the first formula. Differentiating in $p_\mu$ gives the second. The limit at $p=0$ also follows directly from the integrable original kernel. The finite-separation coefficient is therefore

$$
-\frac{\mathrm i}{4}
 \frac{b(p_1-\mathrm i p_2)-p_y\bar a}{|d|}
 \int_0^1\exp\!\left(\mathrm i u\,p\cdot d
              -|p|\,|d|\sqrt{u(1-u)}\right)du .
$$

For $a=0$ and $b\downarrow0$, the result is $-\mathrm i(p_1-\mathrm i p_2)/4$, the source coefficient of $-\tfrac12\partial_z A_x$. For $d=(0,1,0)$ and pure topological momentum $p=(1,0,0)$ the coefficient is imaginary. Its imaginary part lies strictly between $169908188678746/10^{15}$ and $169908188678749/10^{15}$.

For any nonnegative integer $m$, the degree-$m$ integral of the exponential Taylor polynomial is
$$
\sum_{\substack{j,k\ge0,\ j+k\le m\\\mathrm{Taylor\ powers}}}
 \frac{(\mathrm i p\cdot d)^j(-|p|\,|d|)^k}{j!\,k!}
 B(1+j+k/2,1+k/2).
$$
Here $B$ is the Euler beta integral. The absolute remainder is at most $(|p\cdot d|+|p|\,|d|/2)^{m+1}/(m+1)!$ by Taylor's integral remainder on the closed left half-plane. The displayed bounds on the imaginary part use the alternating orders 12 and 13 and an independent integration after $u=(1-\cos\theta)/2$. [Fourier checks](parallel.py)

## A transverse third line

Let $a=0$, $b>0$, and place a third line in the positive $y$ direction at $x=0$ and spectral parameter $z_3\ne0$. After integrating along this line and along $x$, its insertions into the two-propagator graph give $A_x=1/(z-z_3)$ in the preceding transverse distribution. Indeed the $dx$ term of its $P'_3$ integrates to $-1/(z-z_3)$, and moving $dx$ to the front of $dz\wedge P'_1\wedge P'_2\wedge P'_3$ gives the second minus sign. Extract the same cubic color $[c_{12},c_{13}]$ as for three transverse lines. At radius $\rho=|z|$ the angular average of $\bar z/(z-z_3)$ is $-\rho^2/z_3^2$ for $\rho<|z_3|$ and zero for $\rho>|z_3|$, by the geometric series on the two circles. The cubic coefficient of $\hbar^2$ becomes

$$
\frac{b}{4z_3^2}\int_0^{|z_3|}\rho^3\,d\rho
 \int_{\mathbb R}\frac{dy}
 {[(y^2+\rho^2)((y-b)^2+\rho^2)]^{3/2}}.
$$

Put $v=u(1-u)$ in the same Feynman parameter. The $y$ integral gives $3\int_0^1\sqrt v\,(\rho^2+b^2v)^{-5/2}du$. Its radial integral gives the following scalar:

$$
\frac1{z_3^2}\left[\frac12-
 \frac b4\int_0^1\frac{\sqrt v\,(3|z_3|^2+2b^2v)}
 {(|z_3|^2+b^2v)^{3/2}}\,du\right].
$$

Let $p_3$ here denote the probability that the line-1 exchange precedes the line-2 exchange on line 3. The two widths in the one-dimensional ordering integral are both $|z_3|$ and the separation is $b$. The last scalar is exactly $(1-p_3)/z_3^2$. Independently, differentiating its bracket in $b$ gives $-3|z_3|^4\int_0^1\sqrt v\,(|z_3|^2+b^2v)^{-5/2}du/4$, the negative convolution density of the two exchanges. The bracket is $1/2$ at $b=0^+$ and tends to zero as $b\to\infty$.

The parallel lines have zero mutual exchange. Adding the two orders on the transverse line gives the full coefficient touching all three lines at this order,

$$
\frac{p_3 c_{13}c_{23}+(1-p_3)c_{23}c_{13}+(1-p_3)[c_{13},c_{23}]}{z_3^2}
=\frac{c_{13}c_{23}}{z_3^2}.
$$

The collision reproduces the derivative in (5.7) acting on $1/(z-z_3)$, including its sign. [Three distinct directions](README.md) · [Independent radial primitive and convolution](parallel.py)
