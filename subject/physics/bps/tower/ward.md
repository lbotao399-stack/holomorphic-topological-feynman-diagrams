# A coefficient of the one-loop image that annihilates classical boundaries

Use the ordered components of [the supercharge](../BPS.md). In particular
$x_\varnothing=igc$, $x_i=\gamma^i$, $x_{jk}=-\beta_i$ for cyclic
$(i,j,k)$, $x_{31}=-x_{13}$ and $x_{123}=b/(ig)$. A $+$ or $-$ jet
means one $\partial_{+\dot+}$ or $\partial_{+\dot-}$, respectively.
The [fan formula](../../../../sources/LLC_main.tex) gives
$Q_0=i\widetilde Q_0/2$ and $Q_1=\widetilde Q_1/(64\pi^2)$.
We work with invariants in the relative complex, omitting only the
undifferentiated ghost.

Take the highest exterior coefficient in the three undifferentiated
two-index letters. For $\mathfrak{sl}_2$ its order is

$$
 x_{12}^e x_{12}^h x_{12}^{\mathrm f}
 x_{13}^e x_{13}^h x_{13}^{\mathrm f}
 x_{23}^e x_{23}^h x_{23}^{\mathrm f}.
$$

Here $e,h,\mathrm f$ are the matrix units $E_{12}$, $E_{11}-E_{22}$,
$E_{21}$, respectively. In general use the same order of subsets and
a fixed order of the adjoint components in each subset.
Write $[\mathrm{top}]$ for this coefficient, keeping the listed odd
variables on the left.

## Seven coefficients

Fix an adjoint element $H$ and put $x_{123}=tH$. Keep the three
two-index letters arbitrary. In each row set every remaining letter
and jet to zero except the entries in that row. The variables $u,v$
are even, $\eta$ is odd. Evaluate a polynomial on the row and extract
the indicated coefficient after $[\mathrm{top}]$.

| Row | Additional entries | Coefficient |
|---|---|---|
| 1, for each cyclic $(i,j,k)$ | $x_i=uH,\ (x_{jk})_-=\eta H,\ (x_{123})_+=vH$ | $[u\eta v]$ |
| 2, for each cyclic $(i,j,k)$ | $(x_i)_+=uH,\ (x_{jk})_-=\eta H$ | $[u\eta]$ |
| 3 | $(x_\varnothing)_-=\eta H,\ (x_{123})_+=vH$ | $[\eta v]$ |

Add the first three coefficients multiplied by $t$, the next three
and the last one. Call this linear functional the seven-coefficient
test. It takes polynomial values in $t$.

**Classical cancellation.** The test vanishes on $\widetilde Q_0 X$
for every invariant $X$, allowing derivative letters of any order.
Expand $\widetilde Q_0 C=[C,C]$ in the odd variables, passing the
odd differential through the ordered monomial in $\theta$. For one
cyclic triple write $y=x_{jk}$. At the three specializations the
only contributing variations are

$$
\begin{array}{c|l}
1& \delta x_{123}=2u[y,H]\\
2& \delta (x_{123})_+=2u[y,H]\\
3& \delta y_-=2\eta[H,y]\quad\text{for each }y .
\end{array}
$$

Indeed $\widetilde Q_0 x_{123}=-2\sum_{\substack{(i,j,k)\ \mathrm{cyclic}\\ \mathrm{flavours}}}[x_i,x_{jk}]$ in the relative complex. Every possible variation
involving both jet directions has a bracket of two multiples of $H$.
The same holds for the variation of $y_-$ in the first two rows
involving two one-index letters. No higher derivative can split into
the available inputs.

In row 1 use the infinitesimal gauge identity on $X$ with odd
parameter $y$ placed on the left. Its action on $tH$ is $t[y,H]$.
The variation of all undifferentiated two-index letters integrates
to zero against the top exterior coefficient. For another flavour the
divergence is the trace of $\operatorname{ad}_y$, and in the $y$
slot the two derivatives of $[y,y]$ each give a trace. They vanish
for a metric Lie algebra. The action on $x_i$ cannot enter after
removing $u$ from the variation and setting $u=0$. The two remaining
variations in that gauge identity are

$$
 [y,\eta H]=\eta[H,y],\qquad [y,vH]=v[y,H].
$$

They give precisely the contribution of flavour $i$ to row 3 and
the contribution of row 2, respectively, with a common factor two.
Thus the sum is zero. This is a polynomial identity including the
coefficient of $t^0$.

## Two field-strength inputs

Now let $X$ have no derivatives. Set the one-index letters to zero
and denote $[\mathrm{top}]X$ by $P(x_{123})$. The first row cannot
occur in the one-loop output. Its jets carry five odd indices in
total, and the two inputs have at most six before the Berezin
integral removes three. Each of rows 2 and 3 carries three, so both
differentiated inputs must be $x_{123}$. All spectators are
undifferentiated.

The two functional derivatives of $x_{123}$ each give $-1$.
The resulting one-loop factor is $1/2$ times the ordered difference
of $+$ and $-$ derivatives on the endpoints. In
$(\partial_{+\dot+} C)(\partial_{+\dot-} C)$ the selected
products on rows 2 and 3 have odd-coordinate parts
$\theta^i\theta^j\theta^k$ and $\theta^1\theta^2\theta^3$.
In the other order both signs change. The $1/2$ cancels, with
$(-1)^{\dim\mathfrak g}$ from restoring the exterior product to
the left. Let $g$ be the invariant metric used on the propagators,
and $C_{ADR}$ the lowered structure tensor. The colour chain is

$$
 g^{IA}g^{JB} C_{ADR}g^{RS}C_{BSE}H^D H^E
 =-(\operatorname{ad}_H)^I{}_R
   (\operatorname{ad}_H)^J{}_S g^{RS}
 =(\operatorname{ad}_H^2)^I{}_R g^{RJ}.
$$

The two derivatives of the scalar polynomial already count ordered
input pairs. On $\widetilde Q_1 X$ the seven-coefficient test is

$$
 4(-1)^{\dim\mathfrak g}
 (\operatorname{ad}_H^2)^I{}_R g^{RJ}
 (\partial_I\partial_J P)(tH).
$$

For the rank-two basis, $g^{e\mathrm f}=g^{\mathrm f e}=-1/2$,
$g^{hh}=-1/4$, and $\operatorname{ad}_h^2$ is diagonal with entries
$4,0,4$. Taking $H=h$ gives

$$
 16(\partial_e\partial_{\mathrm f}P)(th).
$$

[Direct check](ward.py) on all 222 admissible pairs of
undifferentiated components. The ordered coefficients multiplying
$\partial_e\partial_{\mathrm f}P$ are $0,4$ for each cyclic triple
and $4$ on row 3. The classical transpose has 18 terms before the
two orbit derivatives and none afterwards. [Replay](ward.log).

## Simple gauge algebra

For a simple Lie algebra write
$\operatorname{tr}_{\rm ad}(\operatorname{ad}_X\operatorname{ad}_Y)=b\,g(X,Y)$. Invariance of the exterior volume implies invariance
of $P$. For a basis $T_I$, differentiate the invariant identity
$dP_H([T_I,H])=0$ along $[T_J,H]$ and contract with $g^{IJ}$.

$$
\begin{aligned}
 g^{IJ}d^2P_H([T_I,H],[T_J,H])
 &=-dP_H\big(g^{IJ}[T_I,[T_J,H]]\big)\\
 &=-b\,dP_H(H).
\end{aligned}
$$

For the last identity, pairing the double bracket with $Y$ gives
$\operatorname{tr}_{\rm ad}(\operatorname{ad}_H\operatorname{ad}_Y)$.
The left side is minus the colour-chain contraction. For a
homogeneous part of degree $k\ge2$ the test is therefore

$$
 4(-1)^{\dim\mathfrak g} b\,k\, t^{k-2} P(H).
$$

There is no invariant linear part. Consequently a derivative-free
class can survive $d_1$ only if its highest exterior coefficient
at $x_i=0$ is constant. This is a necessary condition. The
[first excitation](README.md) has a nonzero constant and still lifts.
