# The common-centre flux and the sign of a Bethe contribution

**[P+C]** The four [magnetic horizon tests](horizon.md)
also arise from the two-node localization integrand.
Use the two separate, integer-normalized topological sources
of [the monopole dictionary](page.md). Keep the ordinary
unit periods of their fugacities. Allow a common fractional
shift of the colour fluxes within each node.

For honest unshifted gauge bundles each chiral with R-charge
$1/2$ requires even $m=g-1$, as in [Azzurli et al. §3.3](https://arxiv.org/abs/1707.04257).
The sector considered here couples the R bundle to the node
centres. It has an equivalent presentation with ordinary
integer fluxes and extra background couplings. The comparison
is of allowed sectors and regular Bethe contributions. It
does not identify a complete index with a black-hole entropy.

## Integrality

Take $A$ arrows in $(\mathbf N_1,\overline{\mathbf N}_2)$
and $B$ in the reverse representation, two of each. Write
$\mathfrak m_{1i},\mathfrak m_{2j}$ for their colour flux
labels on $\Sigma_g$. The vector roots require integral
differences within each node. The two arrow determinant
exponents in [Benini and Zaffaroni (2.25)](https://arxiv.org/abs/1605.06120)
are

$$
 \mathfrak m_{1i}-\mathfrak m_{2j}-m/2,\qquad
 \mathfrak m_{2j}-\mathfrak m_{1i}-m/2 .
$$

Thus all the exponents are integers precisely for

$$
 \mathfrak m_{1i}=n_i+\eta,\qquad
 \mathfrak m_{2j}=\widetilde n_j+\eta+m/2,\qquad
 n_i,\widetilde n_j\in\mathbb Z .
\tag{1}
$$

They then reduce to $n_i-\widetilde n_j-m$ and
$\widetilde n_j-n_i$. These are the ordinary exponents
for $R(A)=0,R(B)=1$. Every quartic has charge two.
The one-loop square roots give no extra sign under a colour
holonomy shift because each arrow exponent occurs twice.

Write $x_i,\widetilde x_j$ for the gauge fugacities and
$\xi_1,\xi_2$ for the topological fugacities. The extra
classical factor from (1), by (2.20)–(2.23) of the same
reference, is

$$
 \left(\prod_{i=1}^{N_1}x_i\right)^{(k+h)\eta}
 \left(\prod_{j=1}^{N_2}\widetilde x_j\right)^{-k(\eta+m/2)}
 \xi_1^{N_1\eta}\xi_2^{N_2(\eta+m/2)} .
\tag{2}
$$

Single-valuedness gives exactly [the four congruences](horizon.md).
The first two powers implement mixed gauge-background flux
insertions. The last two test the total determinant fluxes.
Changing the global form of the topological sources can
change that last test.

For a fixed twist at every genus choose
$\eta=m e_1$, $\eta+m/2=m e_2$. The pair
$(e_1,e_2)=(0,1/2)$ works when the second node has even
rank and level, and $(-1/2,0)$ works when the first does.
In the ordinary integer-charge presentation the mixed
Chern–Simons levels are $(k+h)e_1,-k e_2$. The topological
background levels are $N_1 e_1,N_2 e_2$. Even the classical
pure R shift $N_1(k+h)e_1^2-N_2 k e_2^2$ is an integer
in these two cases. This realizes (1) without assigning
fractional Chern numbers to ordinary line bundles.

## Squaring at a Bethe root

In the sign convention of (2.26) and footnote 7 of
[Benini and Zaffaroni](https://arxiv.org/abs/1605.06120),
denote the two matter products by

$$
\begin{aligned}
 A_*&=\prod_{i,j}\prod_{\alpha=1}^2
  \frac{(x_i y_{A_\alpha}/\widetilde x_j)^{1/2}}
       {1-x_i y_{A_\alpha}/\widetilde x_j},\\
 B_*&=\prod_{i,j}\prod_{\alpha=1}^2
  \frac{(\widetilde x_j y_{B_\alpha}/x_i)^{1/2}}
       {1-\widetilde x_j y_{B_\alpha}/x_i}.
\end{aligned}
$$

The indices $i,j$ run over the two colour sets and the four
matter fugacities $y$ multiply to one. Let
$D_1=\xi_1^{N_1}(\prod_i x_i)^{k+h}$,
$D_2=\xi_2^{N_2}(\prod_j\widetilde x_j)^{-k}$.
Raising one integer colour flux by one multiplies the
integrand by its Bethe operator. At a regular Bethe solution
each such operator is one. Multiplication over each node gives

$$
 D_1 A_*/B_*=1,\qquad D_2 B_*/A_*=1 .
$$

Write $J$ for the determinant of the logarithmic derivatives
of the Bethe operators divided by the product of the vector
factors $1-x^\alpha$ over roots of both nodes. By (1.4)–(1.6)
the contribution at genus $m+1$ in the shifted sector is the
$m$th power of

$$
 \mathcal H_e=J A_*^{-1}D_1^{e_1}D_2^{e_2}.
$$

The powers of $D_i$ here mean the **monomials** in (2) at
$m=1$. No square-root selection is left. Since
$2e_i\in\mathbb Z$ and $2e_2-2e_1=1$,

$$
 \boxed{\displaystyle
 \mathcal H_e^2=
 \frac{J^2}{A_*^2}(B_*/A_*)^{2e_1}(A_*/B_*)^{2e_2}
 =\frac{J^2}{A_* B_*}.}
$$

This is the ordinary universal genus-three weight. Even
powers agree vacuum by vacuum. For odd powers the monomial
fixes a sign which can depend on the vacuum.

## Thirty regular vacua

Take $U(1)_5\times U(2)_{-4}$, $(e_1,e_2)=(0,1/2)$ and
$\xi_1=\xi_2=1$. Use matter fugacities $(2,3,1/2,1/3)$
in arrow order, pairing the square roots reciprocally.
At each colour pair the two $B$ determinants equal the
two $A$ determinants in product. Denote the first-node
holonomy by $x$ and the second pair by $v,w$. Thus

$$
 x^5=1,\qquad v^4=w^4=1,\qquad v\ne w .
$$

There are $5\binom42=30$ solutions modulo the Weyl group.
None is on a matter pole. The Jacobian is $5(-4)^2=80$,

$$
 \mathcal H_e=
 (vw)^{-2}\,\frac{80}{6}
 \frac{(v/x-5+6x/v)(w/x-5+6x/w)}
      {(1-v/w)(1-w/v)} .
$$

The insertion $(vw)^{-2}$ is $+1$ on the two opposite
pairs and $-1$ on the other four. At genus two the
sum over $x$ retains five times the constant term of the
Laurent numerator. For each pair, before the insertion,

$$
 \frac{400}{6}\frac{25+6(v/w+w/v)}{2-v/w-w/v}
 =\begin{cases}
 650/3 & v/w=-1,\\
 2500/3 & v/w=\pm i .
 \end{cases}
$$

The regular sum is $2(650/3)-4(2500/3)=-2900$.
A second calculation uses cyclic shifts on
$\mathbb Q^5\otimes\Lambda^2\mathbb Q^4$.
Symmetric Laurent operators in the two four-cycles preserve
the exterior square. The denominator is invertible there.
The insertion commutes with the handle operator, squares
to the identity and has eigenspace dimensions $10,20$.
Tracing the $m$th matrix power gives the same root sum
at every genus by simultaneous Fourier diagonalization.

The [replay](twist.py) compares both routes at genera one
through seven. These are regular sums at the displayed
fugacities. The [limit from generic fugacities](branches.md) adds eleven
more branches. The genus-two sum becomes $-34445/12$.

[Results](twist.log) · [Horizon lattice](horizon.md)
