# Two-loop Chern–Simons anomaly on commuting fields

**[P+C]** Take the [cubic Chern–Simons theory and theta kernel](../../../foundations/text/sections/s09_quantization.tex)
at $T=1$, zero topological momentum, and positive even holomorphic
dimension $H$. Write $\omega_2$ for its two-loop cochain and $N_2^{(1)}$
for the normalization multiplying the sum of bare kernels and colours.
Use an ordinary reductive gauge algebra with invariant nondegenerate
form $\kappa_{\mathfrak g}$. On the external wave $h_v e^{p_v\cdot z}$,
$h_v$ is Cartan-valued, the momenta $p_v$ sum to zero and the leg label
$v$ ranges from 1 to $2H$.

For each ordered root pair $\alpha,\beta$ with $\alpha+\beta$ a root,
let $p,q$ be the maximal numbers of steps from $\beta$ in the
$-\alpha,+\alpha$ directions along its root string. The length
$(\alpha,\alpha)$ uses the inverse Cartan form. In a determinant with
subscript $v$ the displayed vectors are columns in leg order. Then

$$
\boxed{\displaystyle
-\frac{\omega_2|_C}{\pi N_2^{(1)}}=
\frac{(-1)^{H/2}}{12}
\sum_{\substack{\alpha,\beta,\ \alpha+\beta\ \mathrm{roots}\\
                 \mathrm{ordered\ root\ pairs}}}
\frac{(\alpha,\alpha)}2(p+1)q\,
\det_v\begin{pmatrix}\alpha(h_v)p_v\\ \beta(h_v)p_v\end{pmatrix}.}
$$

At $H=4$ the left hand side is precisely $o'|_C$ of
[the nine-dimensional assembly](../../../../papers/unified/sections/s17n_nine.tex).
The formula fixes the **entire** Cartan tensor for each metric,
including all exceptional simple algebras.

## Colour at the two junctions

Let $\gamma=-\alpha-\beta$. Choose root vectors with
$\kappa_{\mathfrak g}(E_\alpha,E_{-\alpha})=1$ on each opposite pair.
The two cubic junctions contract the invariant tensor
$f(X,Y,Z)=\kappa_{\mathfrak g}([X,Y],Z)$ with its metric dual. Invariance
forces the three weights to sum to zero. The terms with a zero weight
give zero after alternation since the remaining paths have proportional
weights. For three nonzero weights, invariance gives

$$
\begin{aligned}
& f(E_\alpha,E_\beta,E_\gamma)
 f(E_{-\alpha},E_{-\beta},E_{-\gamma})\\
&=\kappa_{\mathfrak g}([E_\alpha,E_\beta],[E_{-\alpha},E_{-\beta}])\\
&=-\kappa_{\mathfrak g}([E_{-\alpha},[E_\alpha,E_\beta]],E_{-\beta})
=-\tfrac{1}{2}(\alpha,\alpha)(p+1)q .
\end{aligned}
$$

For the last step rescale the lowering operator by $2/(\alpha,\alpha)$.
The weight of $E_\beta$ is $p-q$ in the string of highest weight
$p+q$. Lowering after raising gives $q(p+1)$ by commuting the raising
operator past $q$ lowerings from the highest vector. The $2H$ adjoint
actions on the paths simply multiply by the corresponding weights.
Reversing all roots leaves the product unchanged.

## The sum over path lengths

The three paths of $\Theta_{\ell_1\ell_2\ell_3}$ carry respectively
$r=\ell_1-1$, $s=\ell_2-1$, $t=\ell_3-1$ external slots. Their lengths
satisfy $r+s+t=2H$, $0\le r,s,t\le H$. The complementary lengths
$\bar\ell_1=H-r,\bar\ell_2=H-s,\bar\ell_3=H-t$ sum to $H$.

The split determinant $\operatorname{Sp}$ of the kernel has first
path in the upper block and second path in the lower block, with the
third split between them. Stack the three sets of momentum columns as

$$
\begin{pmatrix}
\mathbf p_1&0&\mathbf p_3\\
0&\mathbf p_2&\mathbf p_3
\end{pmatrix}.
$$

Here $\mathbf p_i$ lists the momentum columns on path $i$ in order.
Moving the selected $\bar\ell_1$ columns across the $s$ lower-block
columns gives determinant $(-1)^{s\bar\ell_1}\operatorname{Sp}$.

To alternate the colours multiply the three column types by
$z_1\alpha(h_v),z_2\beta(h_v),z_3\gamma(h_v)$, with $z_1,z_2,z_3$
formal variables for path counts. Sum the three choices in each
column before taking the determinant. The new matrix is obtained
from the two-row-block matrix of the boxed formula by the block action

$$
\begin{pmatrix}z_1-z_3&-z_3\\-z_3&z_2-z_3\end{pmatrix}
\otimes\mathbf1_H .
$$

The coefficient of $z_1^rz_2^sz_3^t$ in its determinant is

$$
[z_1^rz_2^sz_3^t](z_1z_2-z_1z_3-z_2z_3)^H
=(-1)^t\frac{H!}{\bar\ell_1!\bar\ell_2!\bar\ell_3!}.
$$

Each assignment occurs $r!s!t!$ times in the original alternation.
The kernel contains the reciprocal factorials. Its sign combines as

$$
\binom H2+\ell_1\ell_2+1+s\bar\ell_1+t
\equiv H/2\pmod 2.
$$

The automorphisms reverse the two junctions or permute equal paths.
Replacing the sum over sorted shapes divided by automorphisms by the
ordered sum thus gives a factor $1/(2\cdot3!)$. The absolute scalar
left after removing $\pi$ is

$$
\begin{aligned}
&\frac{2(H+1)!H!}{12(2H+2)!}
\sum_{\substack{\bar\ell_1+\bar\ell_2+\bar\ell_3=H\\
                  \mathrm{ordered\ complementary\ lengths}}}
\prod_{k=1}^3\binom{2\bar\ell_k}{\bar\ell_k}\\
&=\frac{2(H+1)!H!}{12(2H+2)!}[z^H](1-4z)^{-3/2}
=\frac{2(H+1)!H!}{12(2H+2)!}\frac{(2H+1)!}{H!^2}
=\frac1{12}.
\end{aligned}
$$

This proves the formula. At $H=4$ the four signed graph contributions
per root pair, with the junction sign removed, are
$1/36,\,2/63,\,1/70,\,1/105$ before summing. Their sum is $1/12$.

## A real cycle and all ranks

Take $H$ fields equal to $x$ and $H$ equal to $y$ in the real span of
simple coroots. Use the $H$ coordinate covectors followed by their
negatives as momenta. The determinant becomes

$$
\big(\alpha(x)\beta(y)-\alpha(y)\beta(x)\big)^H.
$$

For a compact-type form positive on this real Cartan all summands
inside the common sign are nonnegative. A pair of adjacent simple
roots has a sum which is a root. Taking $x,y$ dual to that pair gives
a strictly positive summand. A change of invariant form on the
simple factor rescales all its coefficients by the same nonzero scalar.
The cycle therefore detects a nonzero bare class on **every simple
factor of rank at least two**. Rank one has zero detector. For type A,
[the first-jet argument](stacks.md) also proves exactness in rank one.

For $\mathfrak{gl}_N$ with the defining trace, write $x_i,y_i$ for the
diagonal entries of $x,y$. Each unordered triple of distinct eigenvalue
labels gives 12 ordered pairs up to the choice of two successive roots
$e_i-e_j,e_j-e_k$ and their negatives, each of weight one. Thus

$$
-\frac{\omega_2|_C}{\pi N_2^{(1)}}
=(-1)^{H/2}
\sum_{\substack{1\le i<j<k\le N\\ \mathrm{eigenvalue\ triples}}}
\big((x_i-x_k)(y_j-y_k)-(x_j-x_k)(y_i-y_k)\big)^H .
$$

In particular $\mathfrak{sl}_3$ on the simple coroots gives $3^4=81$.
For the orthogonal and symplectic families choose the first two
coordinate vectors in the diagonal Cartan with entries in opposite
pairs. Write $n$ for the rank. In the defining trace metric
$(e_i,e_j)=\delta_{ij}/2$ on the dual coordinate vectors.

| Algebra | Value of $(-1)^{H/2}(-\omega_2|_C)/(\pi N_2^{(1)})$ |
|---|---:|
| $\mathfrak{so}_{2n}$ | $2(n-2)$ |
| $\mathfrak{so}_{2n+1}$ | $2(n-2)+1$ |
| $\mathfrak{sp}_{2n}$ | $2(n-2)+2^{H+1}$ |

Indeed, for each third coordinate there are four sign choices modulo
common negation for a triangle of long-index pairs $\pm e_i\pm e_j$.
Each orbit of twelve has weight $1/2$ and unit absolute determinant
on the selected plane. The short roots of type B give two extra
orbits of weight $1/2$ and unit determinant. The long roots of type C
give two extra orbits of weight one and absolute determinant two.
On arbitrary fields supported on a fixed set of coordinates a
triangle with two unsupported coordinates has determinant zero, so
the old affine dependence follows without interpolation. In type A
support in the first three simple coroots uses four diagonal positions.

[Replay](verify_roots.py) checks 191 shapes through $H=20$, 21,576
ordered nonzero root triples against structure constants, and all
45 original nine-dimensional graph sums on three probes each for
15 algebras modulo the first archived prime. The rational root formula
also recovers the four [historical affine zeros](../../../../explore/taxonomy/cs-class/family_sosp.log).
The rank-two coefficients $81,32,256/3$ use the archive's respective
Cartan bases and forms.
