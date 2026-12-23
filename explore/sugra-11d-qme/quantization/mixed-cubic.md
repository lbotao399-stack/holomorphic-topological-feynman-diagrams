# A single cubic residue for the two-exterior obstruction

Use the [normalized quotient](mixed-normal.md) with $A=b_{0,2}$, $B=b_{0,3}$ and $x=c_{2,0}$. Inverting $B$ embeds the normalized quotient **as a complex** in the tangential complex at $A=x=0$, $B\ne0$. We give its image explicitly. In exterior degree zero of the normalized complex this computes the kernel of the [first singular boundary](mixed-strata.md) $M_3\to M_4$. In higher degrees it gives a subcomplex test. Injectivity on cohomology in those higher degrees is not asserted.

## Elimination at the cubic

In $C[A^{-1}]/C$, retain the $x$ column modulo the differentials of the $x$-free column, as in the [pole normalization](mixed-normal.md). Invert $B$ in the coefficient rings of both columns. Set
$$
             \theta=DA=7Bx+6A^2 c_{3,0}.
$$
Changing from $x$ to $\theta$ leaves the subspace of $x$-free expressions unchanged. In a polynomial $H$ in the letters other than $A,x$, allowing $B^{-1}$, write $XH$ for the coefficient of $x$ on the left in $DH$. In these coordinates the $\theta$ coefficient of $D(A^{1-p}H)$ is
$$
             (1-p)A^{-p}H+A^{1-p}\frac{XH}{7B}.
$$
The operator $X$ has regular coefficients before inverting $B$. It can introduce nonnegative powers of $A$, which are always expanded before treating a new pole.

For a normalized element $x\sum_{p\ge1}A^{-p}F_p$, start with $\theta$ coefficient $\sum_p A^{-p}F_p/(7B)$. Retain only negative powers of $A$. In descending pole order, replace $A^{-p}H$ for $p>1$ by
$$
                     A^{1-p}\frac{XH}{7(p-1)B}.
$$
The simple pole coefficient is the required residue. The replacement is exactly subtraction of a boundary modulo the $\theta$-free column. Over the localized coefficient ring every nonsimple pole has a unique such elimination. No nonzero differential from the $\theta$-free column has only a simple pole, by its highest pole equation. Thus the remaining column is precisely $\theta/A$ times the tangential complex. Its differential is the tangential differential with the sign reversed, since $D\theta=0$ and multiplication by $A$ or $\theta$ kills $\theta/A$ in the quotient. This agrees with the sign used for the normalized differential.

## Image and injectivity

Suppose $m>1$ is the largest nonzero pole of the input. Then $F_m$ does not involve $B$. The [moment formula](mixed-regular.md#the-finite-differential) gives
$$
                     XB=9 b_{0,4}-36 A b_{1,2}.
$$
Each step lowers the pole in $A$ by at least one and increases the pole in $B$ by at most two. Equality in this latter bound requires differentiation of the inverse power of $B$. Consequently at the highest possible $B$ pole the residue has coefficient
$$
 [B^{1-2m}]\operatorname{res}
   =\frac{(-9)^{m-1}(2m-3)!!}{7^m(m-1)!}
                 b_{0,4}^{m-1}F_m .
$$
Here $(2m-3)!!$ is the product of the positive odd integers through $2m-3$. Every lower pole in $A$ gives strictly smaller pole order in $B$. Multiplication by $b_{0,4}$ is injective also on exterior coefficients. A lone simple pole maps to $F_1/(7B)$. This proves injectivity in all exterior counts.

Conversely a tangential cochain lies in the image precisely under the following finite test. While the pole order in $B$ exceeds one it must be odd, say $2m-1$. Its leading coefficient must be divisible by $b_{0,4}^{m-1}$. Use the displayed identity to recover $F_m$, and subtract the **entire** residue of $x A^{-m}F_m$. Repeat on the remainder. Every expression with pole at most one comes from the simple pole. Homogeneity is preserved in the test, since the factor $\theta/A$ has $S=W=0$.

The [tangential calculation](mixed-strata.md#the-tangent-action) identifies the closed scalar inputs in this test with polynomials in the unmatched coordinates over $\mathbb C[B,B^{-1}]$. For $r=3$ there are no further supported normal poles. Thus at scalar exterior count two, scaling $5T$ and excess $4T-4+h$, $T>0$ odd, the regular kernel is the space of such invariants passing the residue test, modulo the punctured connecting image. For $h=0$ this image is the single nonzero [period](mixed-period.md), and for $h=12,16$ it is zero. For example the two dimensions before the test at $T=13$ are $3738$ and $108560$ in frame degrees zero and twelve, by the [character replay](mixed-strata.log).
