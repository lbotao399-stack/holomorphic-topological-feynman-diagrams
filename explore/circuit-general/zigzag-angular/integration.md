# Exact reduction after the angular sums

Write $z$ for the last plane coordinate, $b=\bar z$, $W=z-b$,
$X=\log(zb)$ and $Y=\log((z-1)(b-1))$. For the binary single-valued
words used in [the endpoint algebra](../graphical/REPORT.md), put
$$
 F=P_{01}-P_{10},\qquad G=P_{010},\qquad K=P_{0100}-P_{0010}.
$$
The lowercase letters $g,k$ are $G,K$ evaluated at $1-z$. Write $M$ for
a product of these functions and $X,Y$. Only $F,K,k$ are odd under
interchanging $z,b$. All integrals below use $d^2z/\pi$.

## Common cutoffs

Apply [partial fractions](../three-stars/plane.py) to the rational
factor of each [angular row](spectrum.md) with $b$ fixed. Separate terms
with poles at zero and one, the polynomial part and the principal part
at $z=b$. In the last part only $b$ occurs in the rational coefficients.
Use a single cutoff for the entire sum. Remove the disks of radius
$\epsilon$ about zero and one, the exterior of the disk of radius
$1/\epsilon$ about zero, and the strip $|\operatorname{Im}z|<\delta$.
First take the constant in $\delta$, then the constant in $\epsilon$,
retaining no logarithms. Local series for the words supply powers and
logarithms, so these constant operations are linear. The finite sum
represents an absolutely convergent integral by the strict scalar cuts.
Its two successive limits give that integral, which is thus the sum of
the individual constant parts.

Write $\mathcal B(H)$ for the finite part of the integral of
$\partial_z H$. The [circle formula](boundary_words.md) gives the outer
boundary minus both inner ones. It includes the endpoint effects from
the strip. The following identities describe [integrate_z5.py](integrate_z5.py).

## Higher poles and parity

For a rational function $R(b)$ and $r>1$, integration of a product
derivative gives
$$
 \int\frac{R(b)M}{W^r}
 =\frac{1}{r-1}\left(
 \int\frac{R(b)\partial_z M}{W^{r-1}}
 -\mathcal B\left(\frac{R(b)M}{W^{r-1}}\right)\right).
$$
The [differential equations](diagonal.md) lower word weight by one.
At $r=1$ with even $M$, average with $z\leftrightarrow b$, replacing
$R(b)/W$ by $(R(b)-R(z))/(2W)$. The numerator is divisible by $W$
after clearing its denominators at the two hubs. The [independent
initial-value argument](diagonal.md) eliminates the terms with one odd
factor in the combined residue. This completes both two-factor cases.

For the path with two triangles only the cubic odd terms need another
step. If $R$ has a rational primitive $J$, use
$(\partial_z+\partial_b)W=0$ and exchange $z,b$ in the second derivative.
Since both $M$ and $W$ are odd,
$$
 \int\frac{R(b)M}{W}
 =\mathcal B\left(\frac{(J(b)+J(z))M}{W}\right)
 -\int\frac{(J(b)+J(z))\partial_z M}{W}.
$$
The logarithmic case $R(b)=1/b$ has $M=X^m T$ with $T=F^3$ or $F^2K$.
The same tangential derivative applied to
$X^{m+1}T/(2(m+1)W)$ has vanishing boundary by the three odd factors.
Thus
$$
 \int\frac{X^m T}{bW}
 =\int\frac{X^m T}{2zb}
 -\frac1{m+1}\int\frac{X^{m+1}\partial_z T}{W}.
$$
The extra ordinary term vanishes by parity. Differentiation of $K$ may
leave $F^3 X^2$ which is reduced once more. The [separate check](../../../notes/reviews/2026-12-13-zigzag-v7.json)
gives, in particular, $\int F^3/(bW)=-21\zeta(7)$. The code fails
if any unresolved diagonal coefficient remains.

## Ordinary poles

An ordinary monomial at a single hub $a=0,1$ with power $i\ne-1$
has primitive $(z-a)^{i+1}/(i+1)$. Use the product rule, contributing
the boundary of the product and subtracting the new integral in which
$M$ is differentiated. Exchange the variables, with the parity sign,
if only the $b$ factor admits this primitive. For two simple poles,
shuffle the word product and use
$$
 \int\frac{P_v}{(z-a)(b-c)}
 =\operatorname{Reg}_{\infty}P_{va}-\operatorname{Reg}_{c}P_{va},
 \qquad a,c\in\{0,1\}.
$$
Here the regularized values are the degree-zero constants with all
logarithms discarded. The primitive $P_{va}/(b-c)$ has no inner
residue at the other hub. The nonempty word has zero regularized
value at zero. [ordinary_words.py](ordinary_words.py) tests both
primitive directions and the reflection to the opposite hub, covering
[972 contexts](../../../notes/reviews/2026-12-13-zigzag-ordinary.json).
