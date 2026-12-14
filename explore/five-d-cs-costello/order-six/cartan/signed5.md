# A negative five-length value of the full marked sixth power

On marked five-loop core one take the [physical control](periods5.md),
with zero-based edge labels. Integrate $T_0,T_1,T_2,T_7,T_{10}$ over
the positive orthant. Set $T_{11}=16$ and all other fixed lengths
to $T_e=e+1$. Let $J$ be the resulting $N^6$ scalar from the
[marked position formula](fold.md#five-loops-with-a-distinguished-square-root)
including its $\pi$ and both distinguished square roots, before
the common $1/(6\pi^3)$ and in the original determinant scale.
Then
$$
 -1160041928253770665645437 < 10^{40} J
 < -1160041928253770665645436 .
$$
The [two common angle integrals](lift.md) gave a strictly positive
contribution here. Restoring all terms reverses the sign. Both
sectors below give strictly negative values. This is a value of
the five-length pushforward at one fixed exterior setting.
Six remaining projective integrations and the contributions of
other cores enter the physical coefficient.

## Exact reduction to four coefficients

Use the [lifted samples](lift.md#recovering-the-polynomial-numerator)
for both nonzero placements 97 and 106 among the 17 terms. Sum the
two columns after the signed integer recovery. Write
$t=(T_0,T_1,T_2)$, $x=T_7$, $y=T_{10}$. The resulting integrand
for $J/\pi$ is $P(t,x,y)/U^{15/2}$, with $P$ recovered by exact
interpolation in the [same grid](periods5.md#physical-numerators).
Use the five unscaled [pencils](periods5.json) $A,C,B_1,B_2,B_3$
in the basis $1,y,x,xy$. For distinct $i,j,k$ put $D_i=B_j+B_k$.
One has
$$
 U=C+\sum_i D_i t_i + A\sum_{i<j} t_i t_j,\qquad
 AC=\sum_{i<j}B_iB_j.
$$
Translate to $\xi_i=t_i+B_i/A$, giving $U=A\sum_{i<j}\xi_i\xi_j$.
For the monomial $\xi^k$ apply the [tripod recurrence](tripod.md#four-functions-for-all-moments)
with $m_i=6-k_i$, initial face index 7 and radial multiplier
$4/(12-|k|)$ as in the [shortened rule](poles.md#the-shortened-rule).
The scalar recurrence stores Laurent monomials in
$$
 R_i=A/B_i,\qquad S=\sum_i R_i=A^2C/(B_1B_2B_3),\qquad
 S-R_i=A D_i/(B_jB_k).
$$
Keep the algebraic coefficients of the edge and face recurrences,
putting zero for the initial inverse hyperbolic sine and angle.
The former cancels as in the tripod rule. For angle $i$ the
coefficient is the [translated moment](moving.md#computation)
with the indices cycled to begin at $i$, times $R_i^{12-|k|}$.
For $t^m$ each coefficient receives the translation multiplier
$\binom mk\prod_i(-B_i/A)^{m_i-k_i}$ for $k\le m$.

The scalar radical is $\sqrt{A/C}$, giving $A^{-7}/\sqrt C$
after the determinant multiplier. For each angle write the
multiplier as $\sqrt A/A^8$. Thus after the $t$ integrals one gets
$$
 \frac{N_0}{P_0\sqrt C}+\sqrt A\sum_{i=1}^3
       \frac{N_i}{P_i}\alpha_i,\qquad
 \alpha_i=\arctan\frac{B_i}{\sqrt{AC}}.
$$
Combining terms over the pencils and cancelling by exact division gives
$$
 P_0=A^4 C^2(B_1B_2B_3)^9 D_1^4D_2^2D_3^4,\qquad
 P_i=A^5 B_i^{10}\quad (1\le i\le3).
$$

| Numerator | Degree in each variable | Total degree | Nonzero terms |
|---|---:|---:|---:|
| $N_0$ | 41 | 63 | 1571 |
| $N_1$ | 12 | 21 | 161 |
| $N_2$ | 12 | 17 | 138 |
| $N_3$ | 12 | 17 | 138 |

The [receipt](signed5.json) records digests of the rational
coefficients. Independent contraction with the higher-order moments
after multiplying the numerator by the sixth power of the quadratic
checks all four coefficients at $(1,1),(1,2),(2,1),(2,2),(8,9)$.

## Compact squares and cancellation at the origin

As in the [two-moment calculation](positive.md#compact-integration-domains)
take $u=1047/298$, $v=864/149$, $x=u(s^{-2}-1)$, $y=v(t^{-2}-1)$,
reusing $t$ for a scalar. Use $(s,t)=(rq,r)$ or $(r,rq)$ on two
unit squares with Jacobian $4uv r^{-5}q^{-3}$. For a polynomial
$Z(x,y)$ of total degree $n$ and degree $m$ in $x$ on the first
square or $y$ on the second, set $\widehat Z=r^{2n}q^{2m}Z$.
This is a polynomial in $r^2,q^2$. Apply this rule separately
to each numerator and each of the eight pencils $A,C,B_i,D_i$.
The latter have nonnegative coefficients and positive constant
terms on both squares. In particular
$$
 \widehat D_1=\widehat B_2+\widehat B_3,\quad
 \widehat D_2=\widehat B_1+r^2\widehat B_3,\quad
 \widehat D_3=\widehat B_1+r^2\widehat B_2 .
$$
The denominators $\widehat P_i$ use the same products of compact
pencils. Including the Jacobian, the density becomes
$$
 4uvq^2\left(
 r^{-9}\frac{\widehat N_0}{\widehat P_0\sqrt{\widehat C}}
 +\sqrt{\widehat A}\sum_{i=1}^3 r^{a_i}
            \frac{\widehat N_i}{\widehat P_i}\alpha_i\right),
 \qquad (a_1,a_2,a_3)=(2,-10,-10),
$$
where
$$
 \alpha_1=\frac{\pi}{2}-\arctan
 \frac{r\sqrt{\widehat A\widehat C}}{\widehat B_1},\qquad
 \alpha_i=\arctan\frac{r\widehat B_i}{\sqrt{\widehat A\widehat C}}
 \quad(i=2,3).
$$

The pole at $r=0$ is removable in the sum. To see why absolute
convergence holds even at this fixed setting, use the
[original absolute convergence](fold.md#five-loops-with-a-distinguished-square-root)
separately on the two placements at fixed section $T_{11}=16$.
After extracting the distinguished square root, the numerator is
polynomial in the remaining exterior settings. For almost every
positive such setting the five-length integral converges absolutely
by Fubini. Select an interpolation basis among these settings,
possible since a nonzero polynomial cannot vanish almost everywhere
on an open set. All resulting determinants are comparable by
positive constants uniformly on the five-length orthant, by their
positive cotree expansions. Interpolating the numerator thus gives
absolute convergence at the stated point as well. After integration
in the incident lengths, for almost every real $q$ no negative
power of $r$ can survive in the Laurent expansion. Each coefficient
is analytic in $q$ near the whole closed interval by the bounds
below, so they vanish identically there and on the indicated disks.

## Uniform bound and certified integration

Set $\rho=1/8$, $d=1/20$. Let $F(r,q)$ be any compact pencil.
Allow either variable a complex disk of radius $\rho$ about any
real unit-interval centre while the other is real in $[0,1]$.
Also allow $|r|\le d$ with $q$ on such a disk. The relative
change of $F$ from its real centre, using $r=0$ in the last
case, is less than $3/10$. Indeed, on each of the $64^2$ cells
$[a_0,a_1]\times[b_0,b_1]$ upper bounds by Taylor positivity are
$$
 \frac{F(a_1+\rho,b_1)-F(a_1,b_1)}{F(a_0,b_0)},\quad
 \frac{F(a_1,b_1+\rho)-F(a_1,b_1)}{F(a_0,b_0)},\quad
 \frac{F(d,b_1+\rho)-F(0,b_1)}{F(0,b_0)}.
$$
The [rational scan](signed5.py) gives maximum
$16754147328/55987510795<3/10$.

Use the principal square roots. Each arctangent argument is $rQ$,
with $|\arg Q|\le2\arcsin(3/10)$ and $|Q|<6$, by the bounds
$7F(0,0)/10\le |F|\le13F(1,1)/10$. Thus $\cos(\arg Q)\ge41/50$.
For the centre $r_0$ the distance $|1\pm\mathrm i r_0 Q|$ is
at least $41/50$ by minimizing over the line. Hence
$$
 1/16<41/50-6/8\le |1\pm\mathrm i r Q|<8.
$$
If $rQ$ is purely imaginary then
$|rQ|\cos(\arg Q)\le |r-r_0||Q|<6/8$, giving $|rQ|<1$.
Consequently both principal logarithms avoid the cut and have
magnitude at most $\log16+\pi<7$. Each $|\alpha_i|<9$.

For $|r|\ge d$ bound $r^\ell$ in modulus by $d^\ell$ for
$\ell<0$, by $(9/8)^\ell$ otherwise. For each compact numerator
use the sum of absolute coefficients of $r^{2i}q^{2j}$ weighted
by $(9/8)^{2i+2j}$. Use the preceding pencil lower bounds,
$|\sqrt{\widehat A}|<120$ and $|\sqrt{\widehat C}|>1$.
The resulting sum including $4uvq^2$ is less than $10^{28}$
on both squares, checked rationally. For $|r|<d$ the same bound
follows by the maximum principle using the circle $|r|=d$
and removability, including for $q$ on its complex disk.

Subdivide each axis into twelve equal intervals and apply
76-node Gauss–Legendre on each. The rule is exact through degree
151 and the ratio of half width to disk radius is $1/3$.
By the [positive-weight Taylor estimate](positive.md#error-and-exact-rounding)
the error over both squares is bounded by
$$
 8\cdot10^{28}3^{-152}/(1-1/3)<10^{-43}.
$$
The replay uses 320-bit real balls through summation and restores
$\pi$ after adding this error. With the [folded stream](fold.md#replay-and-rank-scope)
and optionally a cache directory containing the six verified
[lift streams](lift.md#exact-residue-and-checks), run

~~~sh
python3 -B signed5.py /tmp/fold.jsonl --cache /tmp | cmp - signed5.json
~~~
