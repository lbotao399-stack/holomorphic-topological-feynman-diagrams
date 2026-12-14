# Four exact length integrations on any six-loop core

Start with the [33 scalar integrals](core.md) on the fourteen
fifteen-edge cubic cores. Choose any vertex and then any edge away
from the vertex. **All four lengths can be integrated in functions
of weight at most two with letters obtained by square roots.** Thus
each of these terms has a ten-dimensional formula. The other
[ten terms](fractions5.md) have eleven-dimensional formulas.
The rank of the thirty-three functions after the four integrations
is not asserted.

Use the [three incident lengths](tripod.md) first. Keep the fourth
length $y$ free and fix another length to one for the projective
section. All statements about the remaining variables can be read
almost everywhere. Absolute convergence before integrating lengths
gives absolute convergence of the combined fourth integral by Fubini.
Individual partial fractions need not converge. The rule below
uses only convergent definite integrals, even in that case.

## The two affine square roots

Write $x_1,x_2,x_3$ for the three incident lengths and $U$ for the
cycle determinant. Expand as
$$
 U=C+\sum_i D_i x_i+A\sum_{i<j}x_i x_j,\qquad
 B_i=(D_1+D_2+D_3)/2-D_i .
$$
All coefficients are affine in $y$ by the cotree expansion. The
[tripod identity](tripod.md#determinant-degree-and-convergence)
gives $A=U_0$, $a_i=B_i/A$ and $AC=B_1B_2+B_2B_3+B_3B_1$. In
particular all five of $A,C,B_1,B_2,B_3$ are positive for positive
lengths.

Use subscripts zero and one on $A,C$ for the intercept and slope.
The graph after deleting the vertex stays connected on deleting
any other vertex. Thus $A_0,A_1>0$ by taking trees containing and
omitting the fourth edge. Setting the three lengths to zero
contracts a forest, so $C$ is the determinant on the contracted
graph. Contracting the star preserves the property that deleting
the fourth edge leaves the graph connected. Hence $C_1>0$ and
$C_0\ge0$, allowing a loop after contraction.

The four terminal functions are
$$
 L=\sqrt{A/C},\qquad
 \alpha_i=\arctan\!\left(\frac{B_i}{\sqrt A\sqrt C}\right).
$$
The overall multiplier includes $A^{-27/2}$. Put
$a=A_0/A_1$, $c=C_0/C_1$ and introduce the decreasing coordinate
$$
 t=\frac{\sqrt a+\sqrt c}{\sqrt{y+a}+\sqrt{y+c}}.
$$
It goes from one to zero. Setting $z=(\sqrt a+\sqrt c)/t$ gives
$$
 u=\sqrt{y+a}=\frac{z+(a-c)/z}{2},\qquad
 v=\sqrt{y+c}=\frac{z-(a-c)/z}{2},\qquad
 y=u^2-a,\qquad -\frac{dy}{dt}=\frac{2uv}{t}.
$$
These formulas include $c=0$ and $a=c$. They make both $\sqrt A$
and $\sqrt C$ rational in $t$ over the field of the remaining
lengths with square roots adjoined.

## A common list of poles

Use the translated polynomial coefficients $P_k$ in the tripod
formula. Their only possible finite $y$ poles are at $A=0$.
Indeed the common numerator before translation is polynomial in
all lengths by the metric adjugate calculation with the projective
section fixed outside the four edges. Translation introduces just
the $B_i/A$. In the [moment recurrences](tripod.md#four-functions-for-all-moments)
the inverse arm variables are $A/B_i$, their sum is
$A^2 C/(B_1B_2B_3)$ and each pair sum is
$A(B_i+B_j)/(B_iB_j)$. Thus the only additional denominators are
from the same five affine functions and the three $B_i+B_j$.

After reversing the interval the entire density is
$$
 R_0(t)+\sum_{i=1}^3 R_i(t)\alpha_i(t),                         \tag{1}
$$
with rational $R_i$ obtained by the displayed substitution including
$2uv/t$. The possible finite poles in $t$ are zero and the inverse
images of zeros of
$$
 A,\quad C,\quad B_i,\quad B_i+B_j\ (i<j).
$$
The angular derivatives introduce no more, since
$AC+B_i^2=(B_i+B_j)(B_i+B_k)$ for distinct $i,j,k$. In particular
there are at most $1+2+2+6\cdot4=29$ finite poles. The zero sets of
$A,C$ come from $u,v$ respectively. Each other affine equation after
clearing $t^2$ is quadratic in $t^2$ at worst. Constant affine
functions contribute no roots. Cancel common factors and ignore
multiplicities in the list. Coincident letters require no limiting
prescription.

Each angle has finite analytic one-sided germs at both endpoints.
For a rational argument going to positive infinity use
$\arctan w=\pi/2-\arctan(1/w)$. In particular its derivative is
regular there. In the interior there are no poles. The derivative
is a sum of simple poles with algebraic coefficients, by
$$
 d\alpha_i=\frac{1}{2\mathrm i}\left(
 \frac{d(1+\mathrm i w_i)}{1+\mathrm i w_i}
 -\frac{d(1-\mathrm i w_i)}{1-\mathrm i w_i}\right),\qquad
 w_i=\frac{B_i}{\sqrt A\sqrt C}.
$$
Here $\mathrm i^2=-1$. This formula only differentiates logarithms.
The positive real arguments fix the actual initial angles uniquely.

## Definite evaluation without endpoint regulators

By weight one use the ordinary logarithmic integral of
$dt/(t-p)$ and the initial angles. By weight two allow products
of two weight-one quantities and
$$
 \int_0^1\frac{dt}{t-p}\int_0^t\frac{ds}{s-q}.
 \tag{2}
$$
Here $q$ is outside $[0,1]$ and $p$ is either outside $[0,1]$ or
zero. One can equivalently use both integrals based at one with
reversed orientation. The list of poles above is in the original
coordinate. If using $1-t$ replace each letter by its reflection.
All these functions are single-valued along the prescribed intervals.

1. Expand each rational coefficient in (1) into partial fractions.
   At an endpoint $e$ replace every
   $\alpha_i(t)/(t-e)^d$ by
   $(\alpha_i(t)-T_{d-1}(t))/(t-e)^d$, where $T_{d-1}$ is its
   Taylor polynomial at $e$ through degree $d-1$. The omitted
   principal parts together with the principal parts of $R_0$
   sum to zero. Otherwise the combined density would have a
   nonintegrable Laurent term at that endpoint. Use the argument
   at each end separately.
2. Integrate polynomial multiples of an angle and all poles of
   order at least two by parts. A rational primitive of the
   multiplier exists in each case. For the subtracted endpoint
   terms the boundary product there is zero because the primitive
   has pole order $d-1$ and the remainder vanishes to order $d$.
   The new integrand is rational and regular there. Ordinary
   rational integration uses only algebraic evaluations and
   weight-one logarithms.
3. For each remaining simple pole outside the interval subtract
   $\alpha_i(0)$ and integrate the constant separately. For the
   subtracted terms based at zero, integrate the derivative from
   zero to $t$ and apply (2) to its simple fractions. With endpoint
   one use the same construction based at one. The inner integral
   vanishes at its own base point, so (2) converges even for the
   endpoint letter.

This finite rule proves the weight bound and specifies all branches.
It does not separate a conditionally cancelled endpoint into two
infinite values.

## An exact four-dimensional control

As a test in the same numerator space set $A=1$ and
$(a_1,a_2,a_3)=(1+y,1,1)$. For $\xi_i=x_i+a_i$ write
$Q=\xi_1\xi_2+\xi_2\xi_3+\xi_3\xi_1$. The numerator $Q^{11}$
in the tripod rule gives
$$
 \int_{(0,\infty)^4}
 \frac{dx_1\,dx_2\,dx_3\,dy}{Q^{5/2}}
 =\frac{5\pi}{9}-\frac{2\sqrt3}{3}.
$$
Indeed the incident-length integral is
$\frac23\big((\sum_i 1/a_i)L-\sum_i\alpha_i/a_i^2\big)$.
This follows from the same face recurrence with $p=2$ and
$m_1=m_2=m_3=1$. For $s=\sqrt{3+2y}$ put
$\theta=\arctan(1/s)$. Then $\alpha_1=\pi/2-2\theta$ and
$\alpha_2=\alpha_3=\theta$. A primitive including the fourth
differential is
$$
 \frac23\left(s+3\arctan s-s^2\theta+
       \frac{\pi/2-2\theta}{(s^2-1)/2}\right).
$$
Evaluate from $\sqrt3$ to infinity. Conversely, combining
$x_1+y$ first gives the three-dimensional integral with all
lower bounds one and numerator $(\xi_1-1)Q^{11}$ over
$Q^{27/2}$. Expanding the 78 monomials of $Q^{11}$ twice gives
the coefficient vector $(-2,-2/3,2,2)$ in the four tripod functions.
Their values here are $1/\sqrt3,\pi/6,\pi/6,\pi/6$.

[The computation](four_lengths.py) checks both integrations and
enumerates every cotree for every fourth edge. The
[receipt](four_lengths.json) and [independent determinant test](../../../../notes/reviews/2026-12-13-four-lengths.md)
agree on the affine data for all 1,680 choices at the test lengths,
including 42 zero intercepts of $C$. The scalar control tests the
integration formula. The actual three missing coefficients require
the other integrations as well.

~~~sh
python3 -B four_lengths.py | cmp - four_lengths.json
~~~
