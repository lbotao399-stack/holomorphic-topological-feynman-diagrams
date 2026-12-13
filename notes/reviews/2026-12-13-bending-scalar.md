# Review of the bend and the scalar with a spectral shift

[Translated-bend argument](../../explore/line-defects/4d-cs-crossing/bending/README.md) · [Independent recurrence](2026-12-13-bending-scalar.py) · [Exact receipt](2026-12-13-bending-scalar.json)

I checked the deformation and ordering signs against [angular transport](../../explore/line-defects/4d-cs-crossing/fourth/variation/higher.md). The scalar admits a closed Bernoulli-polynomial formula with an arbitrary spectral shift. It passes a separate formal calculation through degree 160, with rank left symbolic.

## Local contact and separation checks

Write $\kappa=N\hbar/(2\pi)$. When a group of ordered points on the curve shrinks, translate by the position at their mean parameter. If $T$ is its tangent and $\beta$ its angle, the first term in a relative endpoint is $\rho v T$ in arclength. The corresponding differential is
$$
 T\,d(\rho v)+\rho v T^\perp d\beta .
$$
The second summand is of the **same** scaling degree as the first. Leaving it out for $d\beta$ along the ordered parameter would change the Ward equation. Higher arclength Taylor terms carry an extra positive radial power without extra spectral character. After averaging the relative spectral rotation they cannot reach the leading Mellin residue. The argument is the same for varying coefficients inside a contracting substring. In particular the local coupling is $E\exp(-\kappa\beta\partial_z)$ at its center, including all the shifted jet coefficients there. Its one-input operation is $+\kappa E\exp(-\kappa\beta\partial_z)\partial_z$ with the insertion differential **first**. The operator obtained by exterior differentiation of the coefficient is the negative of this times $d\beta$. The [orientation calculation](../../explore/line-defects/4d-cs-crossing/fourth/variation/signs.md) is an exterior identity linear in the independent angle differential and therefore commutes with pulling this differential back along the center and the deformation. The cancellation works for a vertical translation, even though in that family $\beta$ has only a component along the curve. The two-input operation vanishes at the common formal translation by the all-order line result.

For the rounded graph with height $f(s)-t$, a block meeting both lines of diameter $r$ has a curve parameter satisfying $|f(s)-t|\le r$. Since $|f(s)-|s||\le1$, the allowed window is contained in the union of windows of radius $r+1$ at $\pm t$. Its center does not acquire a free translation at any scale much larger than $r+1$. A curve block meeting the rounding interval is pinned at that interval. One meeting both affine ends stays within its own diameter of the tip in the horizontal direction. A block free to translate along a curve is therefore on an affine piece at that scale and the internal differences have bounded differential under translation. This last condition matters for the infrared count.

At a cut with $b$ translating pure bulk blocks and $p$ translating one-line blocks there are at least $(3b+p)/2$ interblock edges by trivalence, the internal exterior bound and connectedness, while only $b$ independent bulk center $dz$ factors can grow. If all blocks are pinned, connectedness still requires a large edge. The bounds are strict across every large gap. In truncating the diameter one can retain complete internal dyadic pieces up to a chosen scale, so no sharp distance indicator has to be differentiated in the angular Taylor estimates. The order constraints of the other components are independent of every bulk spectral rotation. At bounded scales the two ray neighborhoods separate, and intercomponent Wilson orders between the neighborhoods become fixed.

## Which spectral arguments occur

Let $z=z_A-z_B$ with $A$ horizontal, and $R_0$ the zero-formal-angle matrix. Without the added spectral shifts the negative crossing at relative angle $-\theta$ equals $R_0(-z-\kappa\theta)$. Reflection in the horizontal axis gives $(-1)^{e+v}$ from $e$ propagators and $v$ bulk integration orientations. This equals $(-1)^{e-v+j}$ since the undeformed jet degree $j$ is even. The reflection is done before the local exponential shifts, whose odd derivatives would invalidate that parity argument.

On a ray lifted to angle $\delta$, the line shift changes the difference to $z+\kappa\delta$. In increasing horizontal orientation on the bent curve the two arguments are therefore
$$
 -(z-\kappa\pi/4)-\kappa\pi/4=-z,
 \qquad z+\kappa\pi/4-\kappa\pi/4=z .
$$
After reversing that curve, take the continuous lift from $3\pi/4$ to $5\pi/4$ when listed in first-line order. The arguments are
$$
 z+3\kappa\pi/4-3\kappa\pi/4=z,
 \qquad -(z+5\kappa\pi/4)-3\kappa\pi/4=-z-N\hbar.
$$
The second-line word in this last product is reversed between the neighborhoods. For local colors $a\otimes b,c\otimes d$ the global word is $ac\otimes db$, whose transpose on line two is $ac\otimes b^{\mathsf T}d^{\mathsf T}$. Thus the second relation multiplies the two separately transposed matrices. The exchange after this transpose squares to $N$ times itself. Using its ordinary square instead would lose the shift in the reciprocal equation.

## Closed coefficients with a marked argument

Put $q=1/N$, $v=u/(N\hbar)$ and $S(v)=A(N\hbar v)$. The two scalar returns read
$$
 S(v)S(-v)=\frac1{1-q^2/v^2},
 \qquad S(v)S(-v-1)=1 .
$$
Write $s$ for an independent shift in the argument $v$. With $B_j(a)$ defined by
$$
 \frac{t e^{at}}{e^t-1}=\sum_{j\ge0}B_j(a)\frac{t^j}{j!},
$$
the answer for the logarithm is
$$
 \boxed{
 [v^{-n}]\log S(v+s)
 =\frac{(-1)^{n+1}}{n(n+1)}
 \{2B_{n+1}(1+s)-B_{n+1}(1+s-q)-B_{n+1}(1+s+q)\},
 \quad n\ge1 .}
$$
In particular the transverse scalar has $s=-\theta/(2\pi)$ if the expansion variable is $v=z/(N\hbar)$. To convert from $v^{-n}$ to $(\hbar/z)^n$ multiply the coefficient by $N^n$.

To prove the formula, denote its right side by $f_n(s)$. The generating series gives $B'_j=jB_{j-1}$ and $B_j(a+1)-B_j(a)=ja^{j-1}$. Hence $f_1=-q^2$ and $f'_n=-(n-1)f_{n-1}$ for $n>1$, giving the exact shift rule
$$
 [s^r]f_n(s)=(-1)^r\binom{n-1}{r} f_{n-r}(0),
 \quad 0\le r<n .
$$
Also
$$
 f_n(0)-f_n(-1)=\frac{1+(-1)^n}{n}q^n.
$$
This is the logarithm of $S(v)(1-q^2/v^2)=S(v-1)$. The unit-step equation and the constant term one determine every coefficient by triangular recursion. The two returns can also be checked separately. Reflection $B_j(1-a)=(-1)^j B_j(a)$ gives $f_n(0)+(-1)^n f_n(-1)=0$, and combining with the last displayed difference proves the other return.

Summing the formula over the shifts $s=jq$, $0\le j<N$, telescopes the central second difference. Only the four arguments $1,1-q,2-q,2$ remain. The sum equals
$$
 \frac{(-1)^{n+1}}{n(n+1)}
 \{B_{n+1}(1)-B_{n+1}(1-q)+B_{n+1}(2-q)-B_{n+1}(2)\}
 =\frac{(-1)^{n+1}}n\{(1-q)^n-1\}.
$$
This is the logarithm of the required determinant product directly.

For an independent computation free of logarithms and Bernoulli polynomials, write $S(v)=\sum_{n\ge0} c_n v^{-n}$, $c_0=1$. The coefficient of $v^{-n-1}$ in the unit-step equation gives
$$
 \boxed{n c_n=-q^2 c_{n-1}-\sum_{j=1}^{n-1}\binom n{j-1}c_j .}
$$
The replay compares this recurrence with exponentiation of the marked formula at $s=0$, and checks the two actual scalar products as series. The first four orders match the independently integrated [matrix](../../explore/line-defects/4d-cs-crossing/fourth/variation/variation.json). The fifth angular difference matches [the transport receipt](../../explore/line-defects/4d-cs-crossing/fourth/variation/higher.json). The full logarithm and scalar through degree twelve and the two angle-dependent matrices at orders five and six match [the translated-bend calculation](../../explore/line-defects/4d-cs-crossing/bending/crossing.json).

## A rank-two parity consequence

At $N=2$, perpendicular angle, let $u=z-\hbar/2$. The exchange coefficient is $b(z)=\hbar A(u)/u$. The second scalar return gives $A(-z-\hbar/2)=1/A(u-\hbar)$. At rank two the determinant product is $A(u-\hbar)A(u)=u/(u+\hbar)$. Therefore
$$
 b(-z)=-\frac{\hbar}{(u+\hbar)A(u-\hbar)}=-b(z).
$$
Also $A(u)+b(z)/2=z b(z)/\hbar$ is even. Consequently the exchange coefficient vanishes at **every even order** at this rank and angle. The full trace $4A(u)+2b(z)$ vanishes at every odd order.

## Replay

Use Python with SymPy and python-flint in this directory.

~~~sh
python3 -B 2026-12-13-bending-scalar.py | cmp - 2026-12-13-bending-scalar.json
~~~

The receipt covers 351,000 coefficient positions for the spectral mark and even powers of the formal inverse rank through degree 160. Its digest uses one line per $c_n$ for $1\le n\le160$, with rational coefficients in increasing powers of $q$, separated by commas and terminated by a newline. The finite checks supplement the formal identities above.
