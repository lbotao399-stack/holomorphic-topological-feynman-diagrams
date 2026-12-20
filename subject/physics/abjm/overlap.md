# What the spin-two towers measure

## A signed trace

**[P]** In the [stable zero-flux integral](magnetic.md), let $x$
count $\Delta+J_3$ and $a,b$ be the two flavour fugacities.
At mode one the two arrow indices satisfy

$$
 (1-x^2)^2(1-f_+f_-)
 =\prod_{\sigma,\tau=\pm1}(1-xa^\sigma b^\tau).
$$

At mode $n$ replace the three fugacities by their $n$th powers.
Thus the plethystic logarithm (the one-particle signed trace)
of the determinant product is

$$
 i(x,a,b)=
 \sum_{\substack{\sigma,\tau=\pm1\\\mathrm{doublet\ weights}}}
 \frac{x a^\sigma b^\tau}{1-x a^\sigma b^\tau}
 -\frac{2x^2}{1-x^2}.
$$

This uses $\prod_{n\ge1}(1-z^n)^{-1}$ as the multiparticle
trace of $z/(1-z)$. The brackets $[x^p]$ take a series coefficient. Write $[i,j]$ for the character of
$\operatorname{Sym}^i\mathbf2_A\otimes\operatorname{Sym}^j\mathbf2_B$,
zero if either label is negative. Removing the allowed spacetime
derivative gives, for $p\ge1$,

$$
\begin{aligned}
 [x^p]\,(1-x^2)i
  ={}&[p,p]-[p,p-2]-[p-2,p]\\
     &+[p-4,p-2]+[p-2,p-4]-[p-4,p-4]
           -\delta_{p,2}[0,0].
\end{aligned}
$$

Indeed $a^p+a^{-p}$ is the difference of the symmetric powers
$p,p-2$ for $p>0$. At $p=2$ the determinant numerator removes
two singlets and the first product supplies one.

The [lowest spin-two mode](graviton.md) at $R=r\ge0$ has
$\Delta=r+3$, so the short graviton multiplet has primary
energy $r+2$. The contributing spin-$3/2$ state has energy
$r+5/2$ and charge $r+1$, hence contributes
$-x^{r+4}[r,r]$, exactly the negative diagonal tower above.
This uses the generic multiplet rule in
[Kim and Kim, §2.1](https://arxiv.org/abs/2108.07182).
At $r=0$ count the massless multiplet once. The opposite sign
at $r>0$ is invisible for the chosen supercharge.

At two fixed positive levels and fixed rank difference the
[magnetic bound](magnetic.md) proves that this determinant
exhausts every fixed degree at large rank. Application to an
opposite-sign pair reached by a [node duality](page.md)
requires that duality. At integral D2 slope there can be
[additional charged sectors](massive.md). The trace tests the
tower but cannot establish uniqueness of a multiplet assignment.

## Measuring the Page ratio with three modes

**[P+C]** Use the Einstein measure in [the spin-two equation](graviton.md).
Use the mean over the internal space for the squared norm,
so the cubic overlap is relative to the three massless gravitons.
This is the coefficient obtained from the Einstein term with
two external derivatives. Terms with internal derivatives and
the AdS three-point integral must also be included to obtain
a boundary correlator.

Take the neutral mode $y$, a charge $r>0$ mode $F_r Y$ and
the opposite charge mode $y F_r \overline Y$, where $Y$ is
any minimal-spin angular harmonic of unit mean square. The
angular integral cancels. With the same $s=x_+^4$ and
$P_s,\mu_s$ as in the radial equation, the squared overlap is

$$
 \frac{I_{r,2} I_{0,0}}{I_{r,0} I_{0,2}},\qquad
 I_{r,p}=\int_{-1}^1 y^p\mu_s(3P_s)^{r/2}\,dy .
 \tag{1}
$$

For **every** $r>0$ this decreases strictly from $5/(2r+5)$
to $7/(3r+7)$. At the endpoints the integrals are beta
integrals with density $(1-y^2)^{1+r}$ and
$(1-y^2)^{2+3r/2}$ respectively, up to constants.

For the derivative set $t=y^2$, $h=2s/(3-s)$ and change variable
to $z=3P_s/(3-s)=(1-t)^2(1-ht)$. Since $P_s'=-4y\mu_s$,

$$
 I_{r,p}=\frac{(3-s)^{1+r/2}}6
    \int_0^1 z^{r/2}\,t(z)^{(p-1)/2}\,dz ,
 \qquad
 \left.\partial_h\log t\right|_z=
  -\frac{1-t}{2+h-3ht}.
$$

For $h<1$ the last expression is strictly increasing in $t$,
hence strictly decreasing in $z$. It is bounded. The logarithmic
derivative of $I_{r,2}/I_{r,0}$ is half the sum of its averages
with weights $z^{r/2}t^{1/2}$ and $z^{r/2}t^{-1/2}$.
Each average is strictly smaller than at $r=0$, since multiplying
by the increasing $z^{r/2}$ has negative covariance with a
strictly decreasing function. This proves the sign for (1).

For example at $r=2$ the squared overlap is

$$
 \frac{7(5-s)(69s^2-338s+429)}
      {13(7-3s)(17s^2-154s+297)} .
$$

The three squared masses $4,10,18$ remain fixed. The interaction
alone determines $s$ and therefore the [Page ratio](periods.md)
$\rho=(1-s)^3/(1+3s)^2$ within this branch.

For the highest angular weights at charges $r,\ell,-r-\ell$
take the lowest radial function at all three legs. In the Hopf
description the positive-charge angular functions are products
of degree-$r$ powers of a highest-weight doublet entry on each
sphere. The two entries use opposite right weights. Each entry
has squared modulus uniform on $[0,1]$, so the product has
mean square $1/(r+1)^2$. Both the angular powers and $F_r$
multiply by adding charges. The relative cubic is then

$$
 \frac{(r+1)(\ell+1)}{r+\ell+1}
 \sqrt{\frac{I_{0,0}I_{r+\ell,0}}{I_{r,0}I_{\ell,0}}}.
$$

[All even radial excitations](radial.md) ·
[Replay](graviton.py) · [Exact checks](graviton.log)
