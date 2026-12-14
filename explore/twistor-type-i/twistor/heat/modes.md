# Two families of global exchange amplitudes

Use the [compactification heat prescription](README.md#both-edges-and-their-homotopy)
on twistor space. The following matrix elements are integrals over
the full twistor space, not evaluations of a symbol at a point.
Write $A$ and $B$ for the lower and upper positive heat lengths,
with $B=\infty$ allowed. Put
$D_\nu=e^{-\nu A}-e^{-\nu B}$. In particular the value of an
ordered contraction with the backward kernel in the
[master solution](README.md#a-finite-scale-solution-and-what-it-fixes)
is obtained by using $-D_\nu$ with $B=\infty$.

With the displayed external data below and integer $m\ge0$, the
ordered gauge-cubic and mixed-disk sewings have values
$$
 \boxed{\begin{aligned}
  \mathcal O_m &=
    \frac{4\pi^3}{\lambda}
    \frac{(3m+2)!(3m+6)!}{(6m+13)!}\ D_{2(2m+4)(2m+5)},\\[2pt]
  \mathcal C_m &=
     \frac{b^2}{64}\frac{5!(2b-8)!(2b+1)!}{(4b+1)!}\ D_{2b(b+2)},
                      \qquad b=2m+6.
 \end{aligned}}                                                        \tag{1}
$$
The closed test is a specified sum of polarized external data.
Both use the ordered multilinear contraction with the first
source on the tail and the second at the head. There is no
unlabelled-graph divisor in this convention. We give separate tree
terms, without combining orders or adding any loop diagram.

## The two modes

Use $\sigma=\sum_{i=0}^3 |Z_i|^2$, and on $Z_0=1$ write
$w=(z,x,y)$, $s=1+|w|^2$. Two useful families are
$$
 \begin{array}{c|c|c}
  \text{source}&\text{local coefficient}&\Delta\text{ eigenvalue}\\ \hline
  \mathcal O(-2) & z^r\bar y^{\,b}/s^b & 2b(b+1)\\
  \Omega^1 & z^r\bar y^{\,b}\,dz/s^b & 2b(b+2)
 \end{array}                                                          \tag{2}
$$
Here $b\ge2$, $0\le r\le b-2$. The sections in the first row
have homogeneous expression
$Z_0^{b-2-r} Z_1^r \bar Z_3^b/\sigma^b$.
For the second row multiply that expression by
$Z_0\,dZ_1-Z_1\,dZ_0$, a horizontal one-form of weight two.
Both extend to the compact space. The corresponding source
with Dolbeault degree one is obtained by applying $\bar D$.
For such an eigenmode $\alpha$ of degree zero and eigenvalue $\nu$,
$$
 H_t\bar D\alpha=e^{-\nu t}\bar D\alpha,\qquad
        \int_A^B hH_t\,\bar D\alpha\,dt=D_\nu\alpha.                     \tag{3}
$$
Indeed $h\bar D\alpha=\Delta\alpha$. The closed line differentiates
the last result by $\partial$.

Here is a coordinate verification of the eigenvalues. Write
$l_i=\bar w_i/s$ and $f=z^r\bar y^b/s^b$. The inverse Hermitian
metric in contraction order is
$g^{i\bar j}=s(\delta_{ij}+w_i\bar w_j)$. Hence
$$
 g^{i\bar j}\partial_{\bar j}f=
 b s\,f\,\delta_{iy}/\bar y,\qquad
   l_i g^{i\bar j}\partial_{\bar j}f=bf .
$$
On the dense set $z y\ne0$ one has
$\partial_i\log f=r\delta_{iz}/z-b l_i$
and $\partial_i\partial_{\bar j}\log f=-b g_{i\bar j}$,
where logarithmic derivatives denote quotients of derivatives.
This gives
$-g^{i\bar j}\partial_i\partial_{\bar j}f=(3b+b^2) f$.
The square-root canonical metric $s^2$ adds $2l_i$ to
the open covariant derivative, subtracting $2bf$.
On a one-form the connection uses
$\Gamma^k_{ij}=-\delta_{ik}l_j-\delta_{jk}l_i$.
The $l_j$ term contracts the $z$ component of the first
displayed vector, which is zero. The remaining term subtracts
$bf$ from the $dz$ coefficient. Multiplication by two from
$h=2\bar D^\dagger$ proves (2). Smoothness removes the
conditions on $z,y$.

## Open edge

For any section $J$ of $E$ or $K$ write $J^\vee$ for its
Hermitian dual coupled to $d\mu$ under Serre integration.
Thus $J^\vee$ is of Dolbeault degree three with coefficients
respectively in $E$ or the trivial line, and
$$
                 \int J J^\vee=\int |J|^2 d\mu .
$$
This convention fixes the phase and scale of the top-degree
external test. For the gauge algebra take
$a=E_{12}-E_{21}$ and $c=E_{23}-E_{32}$ in matrix units.
Set
$$
 X=\frac{Z_1^m\bar Z_3^{m+2}}{\sigma^{m+2}},\quad
 f_0=F X^2,\quad J=F^2 X^3,\quad F=Z_0 Z_1.
$$
The four regular open inputs, in the two ordered pairs, are
$$
          (a X,\ 2 c\,\bar D X),\qquad (c X,\ a J^\vee).
$$
The first gauge cubic supplies $2F X\bar D X=\bar D f_0$;
the second supplies $F X J^\vee$. Here $f_0$ is the first
row of (2) with $b=2m+4,\ r=2m+1$. Thus (3) gives
$D_{2b(b+1)}\int |J|^2d\mu$ before weights. The two cubic
factors and the edge give $\lambda^{-1}$. The trace pairing
$\operatorname{tr}([a,c][c,a])=2$ gives the remaining weight.

For nonnegative integers $k_i$ the volume identity used in
both tests is
$$
 \int_{\bar Y} \prod_{i=0}^3
       \left(\frac{|Z_i|^2}{\sigma}\right)^{k_i} d\mu
   =\pi^3\frac{\prod_i k_i!}{(3+\sum_i k_i)!}.                            \tag{4}
$$
In the affine chart integrate the phases and substitute
$u_i=|w_i|^2/s$ in the three radial integrals, leaving
the constant measure $\pi^3 du_1du_2du_3$ on the simplex.
The integrand $|J|^2$ has exponents $(2,3m+2,0,3m+6)$
by the $E$ metric. This proves the first line of (1).

## Closed edge

Use the regular open sections
$$
 C_j= Z_j Z_1^m\bar Z_3^{m+3}/\sigma^{m+3},
             \qquad j=0,1,2.
$$
Write the polarized disk source at a closed slot as
$$
 L(X,Y)=\tfrac12F^2\big(X\partial Y-(\partial X)Y\big).
$$
Holomorphic wedge and Dolbeault factors are kept separately
in the order of the two inputs. The two derivatives of a change
of frame cancel. In particular
$$
 \beta=L(C_0,C_1)= f\,dz/2,\qquad
 \gamma=L(C_0,C_2)= f\,dx/2,\qquad
 f=\frac{z^{b-4}\bar y^{\,b}}{s^b},\qquad b=2m+6 .
$$
Make the following linear combination of ordered inputs, using
colour $a=E_{12}-E_{21}$ at both tail flags and
$c'=E_{34}-E_{43}$ at both head flags.
At the tail use the sum of
$(\bar D C_0,C_1)$ and $(C_0,\bar D C_1)$, giving
$\bar D\beta$. At the head put
$\chi=(\gamma\wedge\partial\beta)^\vee$ and take half the sum
of $(\chi C_0,C_2)$ and $(C_0,\chi C_2)$.
This gives $\chi\gamma$ since the two terms involving
$\partial\chi$ cancel. The sum of these four pair choices is
taken on the **sources** in the displayed order, with the half
weight on each head choice.

Equation (3) gives $\rho D_{2b(b+2)}\partial\beta$ before the
colour factors. The two identical-colour traces multiply to four.
In the chart,
$$
 \gamma\wedge\partial\beta=
 -\frac b4\,\frac{z^{2b-8}\bar y^{\,2b+1}}{s^{2b+1}}\,dw .
$$
The squared norm of $dw$ is $s^4$, so after removing $b^2/16$
the integrand has exponents $(5,2b-8,0,2b+1)$ in (4).
Restoring $4\rho=1/(4\pi^3)$ proves the second line of (1).
In particular this closed contraction detects the derivative
of the propagating mode and cannot arise from a harmonic field.

## Checks

The [symbolic test](modes.py) verifies the metric, connection,
both eigenvalues with variable exponents, the logarithmic derivatives
of the cubic and disk sources, the one-form wedge, colour traces and
the curvature discrepancy in the [comparison](README.md#metric-variation-and-comparison-with-a-flat-patch).
It computes (4) independently by successive beta integrations and
records the first values of both families. [Receipt](modes.json).

~~~sh
python3 -B modes.py | cmp - modes.json
~~~
