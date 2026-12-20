# Integer powers of the adjacent M2 chain

Independent calculation by Codex `tensor_transfer`. Use the ordered currents, input and orientation of [the noninteger calculation](PERIOD.md). Let $N\ge2$ be the sheet count, $n=N-1$, and $m$ a positive integer. Take
$$
 p=\frac{c^2}{\kappa}=m+1,\qquad \theta=-m,\qquad
 d=c-\frac{\kappa}{c},\qquad \ell=Nm+1 .
$$
For the product of charges $c\alpha_i=c(e_i-e_{i+1})$ on $|-c(e_1-e_N)\rangle$, the output has momentum zero. The ordered bare product and the one additional screening below use the free exponential convention with the common cocycle factors suppressed.

## Ordinary residues

Set $z_1=z$, $z_N=0$, and $t_i=(z_i-z_{i+1})/z$, so $\sum_i t_i=1$. The scalar factor is $z^{-p}\prod_{i=1}^n(z_i-z_{i+1})^{-p}$. The creation factor is
$$
 \exp\left[
 \frac c\kappa
 \sum_{\substack{r\ge1\\\mathrm{oscillator\ modes}}}
 \frac1r\sum_{\substack{1\le i\le n\\\mathrm{roots}}}
 z_i^r(J_{i,-r}-J_{i+1,-r})
 \right]|0\rangle .
$$
All powers have trivial monodromy. For $1\le k\le n$ take a counterclockwise circle in $z$ and then one in every $t_i$ with $i\ne k$ in ascending order. Choose their radii successively decreasing by a factor of four with total less than $1/3$, and put $t_k=1-\sum_{i\ne k}t_i$. Any subset sum containing $t_k$ is nonzero by the total bound. In every other nonempty subset the largest radius exceeds the sum of the rest. All insertion points remain distinct.

Give this torus the sign $(-1)^{k-1}$. Indeed the wedge of the $dz_i$ has Jacobian $(-1)^{k-1}z^{n-1}$ with $t_k$ dependent and $z$ first. Divide each circle integral by $2\pi i$. The outer integral extracts the creation coefficient $[z^\ell]$. For $t^a=\prod_i t_i^{a_i}$ with $a_i$ nonnegative integers, write $R_k(a)$ for the remaining residue. For all $a_i\le m$ with $i\ne k$ it equals
$$
 R_k(a)
 =\left[\prod_{i\ne k}t_i^{m-a_i}\right]
   \left(1-\sum_{\substack{1\le i\le n\\ i\ne k\\\mathrm{gaps}}}t_i\right)^{a_k-m-1}
 =\frac{(m+1-a_k)_{\sum_{\substack{1\le i\le n,\ i\ne k\\\mathrm{gaps}}}(m-a_i)}}{\prod_{i\ne k}(m-a_i)!}.
$$
It is zero if any other $a_i>m$. Here $(q)_r$ is the rising factorial. Thus $D=R_k(0)=(nm)!/(m!)^n$. Denote the period divided by $D$ by $|\chi_k\rangle$.

For positive current modes the screening commutator gives $c(\delta_{ji}-\delta_{j,i+1})z_i^r$ for $J_{j,r}$. Therefore
$$
 \begin{aligned}
 J_{1,\ell}|\chi_k\rangle &= c|0\rangle,\\
 (-J_{j+1,1})^\ell|\chi_k\rangle
 &=(-1)^{(n-1)m}\delta_{jk}c^\ell|0\rangle,\qquad 1\le j\le n .
 \end{aligned}
$$
The second line inserts $c^\ell z^\ell t_j^\ell$. For $j=k$ its numerator is $(-nm)_{(n-1)m}$, giving the stated sign. This proves independence.

These $n$ vectors exhaust the compact-period image of this fixed chain. In each scalar matrix coefficient the $z$ dependence is a Laurent polynomial times $dz$, exact except for $dz/z$. If all $n$ gap powers have negative exponents, multiply the numerator repeatedly by $1=\sum_i t_i$ until every monomial has at least one exponent nonnegative. With that gap dependent the resulting density is Laurent polynomial in $n-1$ independent coordinates. Each term having any exponent different from $-1$ is exact by integrating in that coordinate. The remaining $n$ possible logarithmic forms pair diagonally with the vertex tori. This bound holds also for compact cycles without a product decomposition.

## Limit and highest weight

For the normalized Dirichlet coefficient of [the varying input](PERIOD.md#singular-modes) at fixed $\ell$,
$$
 \lim_{\theta\to-m}
  \frac{\prod_{i=1}^n(\theta)_{a_i}}{(n\theta)_{|a|}}
 =\frac1{nD}
   \sum_{\substack{1\le k\le n\\\mathrm{vertices}}} R_k(a),\qquad
 |a|=a_1+\cdots+a_n .
$$
When $|a|>nm$ the denominator has a simple zero and at least one numerator factor vanishes. The ratio is regular. To compute the value, multiply the compact cubical contour by $(e^{2\pi i\theta}-1)^{n-1}$. Only the all-circle term of each top face survives. Its push-forward under $t_i=s_i/\sum_j s_j$ on $s_k=1$ deforms to the vertex torus by replacing the denominator for $i\ne k$ by $1+\lambda\sum_{j\ne k}s_j$ with $\lambda$ moving from one to zero, keeping $t_k$ dependent. Small radii ensure no individual gap vanishes. Meanwhile
$$
 \lim_{\theta\to-m}(e^{2\pi i\theta}-1)^{n-1}
 \frac{\Gamma(\theta)^n}{\Gamma(n\theta)}
   =(2\pi i)^{n-1}nD .
$$
The limiting normalized state is $\frac1n\sum_{\substack{1\le k\le n\\\mathrm{vertices}}}|\chi_k\rangle$.

For the coefficient $U_s(w)$ of $(d\partial_w)^{N-s}$ in the ordered Miura product, use $U_s(w)=\sum_{\substack{r\in\mathbb Z\\\mathrm{modes}}}U_{s,r}w^{-r-s}$. In the adjacent pair its singular contraction with the screening $V_i(y)$ is
$$
 :\!\left[-\frac{c(J_i-J_{i+1})(w)}{w-y}
             +\frac{dc-c^2}{(w-y)^2}\right]V_i(y)\!:
 =-\kappa\partial_y\frac{V_i(y)}{w-y}
 \quad\text{modulo regular terms}.
$$
The other factors preserve the derivative identity. Every vertex torus avoids all additional poles of the resulting mode primitives. Ordinary Stokes therefore gives
$$
 U_{s,r}|\chi_k\rangle=0\quad(r>0),\qquad
 U_{s,0}|\chi_k\rangle=u_s(-c(e_1-e_N))|\chi_k\rangle .
$$
The eigenvalues $u_s$ are the coefficients in the indicial polynomial in [the mode calculation](PERIOD.md#singular-modes). The stress-tensor weight is $p+(N-1)(p-1)=\ell$. These states are Miura highest weight in the neutral Fock space. The nonzero current action above excludes Heisenberg highest weight.

## The opposite plane

Let $Q'_j$ be the residue of the field with simple-root charge $c'\alpha_j$ for $c'=-\kappa/c$. Pairing with the input gives the nonnegative exponent $\delta_{j1}+\delta_{jn}$. Pairings with distinct roots have no pole. At the same root the residue is
$$
 \frac{c'}{c+c'}\partial_{z_j}V_{c+c'}(z_j),\qquad c+c'=d\ne0.
$$
The derivative is integrated on a strict closed torus. Consequently $Q'_j|\chi_k\rangle=0$ for every $j,k$.

## The same plane

Let $Q_j$ be the residue of the field of charge $c\alpha_j$. Set $z_0=z_N=0$ and use cyclic gaps $g_i=z_i-z_{i+1}$ for $0\le i\le n$. In particular $g_0=-z$. For the extra insertion at $w$ write $y=z_j$, $A=z_{j-1}$ and $B=z_{j+1}$. The untouched gap labels form the set $L_j=\{0,\ldots,n\}\setminus\{j-1,j\}$. In ascending order,
$$
 dz_1\wedge\cdots\wedge dz_n
   =dy\wedge\bigwedge_{i\in L_j}dg_i .
$$
Indeed the left block $g_0,\ldots,g_{j-2}$ has determinant $(-1)^{j-1}$, cancelled by moving $dy$ to the front.

The additional scalar factor at $w$ is $(w-y)^{2p}/[(w-A)(w-B)]^p$. The previous scalar factor contains $(-1)^p\prod_{i=0}^n g_i^{-p}$. Its sign cancels against $(A-y)^{-p}$. Thus every finite dual coefficient takes the form
$$
 \frac{(w-y)^{2p}F(w,y)}
 {[(w-A)(w-B)(y-A)(y-B)]^p}
 \prod_{i\in L_j}g_i^{-p}.
$$
The creation factor gives a polynomial $F$ in the positions, symmetric in $w,y$ since the two roots are equal. Integrate $w$ on a large counterclockwise circle. For $N\ge3$, $A\ne B$ on the chosen torus. The two residues in $y$ are equal. At the same endpoint for $w,y$ the numerator vanishes to order $2p$ while a double residue extracts order $2p-2$. The remaining two cross residues agree by symmetry. Denote either cross residue of the fraction by $R$. Twice $R$ is the double large-circle residue. Its expansion at infinity is polynomial in the other positions and hence in the independent $g_i$ for $i\in L_j$.

As a rational one-form in $y$, the integrated fraction is therefore equivalent up to an exact term to
$$
 R\left(\frac{dy}{y-A}+\frac{dy}{y-B}\right).
$$
A rational primitive of the higher poles is regular on the torus since $A\ne B$. Wedge with every other $dg_i$ so all derivatives of its coefficients in these variables drop out. In this wedge the two displayed forms equal $d\log g_{j-1}$ and $d\log g_j$. The Laurent terms in $R\prod_{i\in L_j}g_i^{-p}$ now integrate to zero except for the coefficient of $\prod_{i\in L_j}g_i^m$ in $R$, by the same exactness calculation as above.

Let $\omega_{\widehat h}$ be the ascending wedge of the $d\log g_i$ omitting gap $h$. The resulting logarithmic form is
$$
 (d\log g_{j-1}+d\log g_j)\wedge
   \bigwedge_{i\in L_j}d\log g_i
 =(-1)^{j-1}(\omega_{\widehat j}+\omega_{\widehat{j-1}}).
$$
On the signed $k$th vertex torus both $g_0,g_k$ wind only around $z$ and each other $g_i$ also winds around its own gap. Hence the integral of $\omega_{\widehat h}$ divided by $(2\pi i)^n$ is $\delta_{h0}+(-1)^{k-1}\delta_{hk}$. The dependence on the initial vertex is exactly
$$
 M_{jk}=\delta_{jk}-\delta_{j-1,k}+\delta_{j1},\qquad
 Q_j|\chi_k\rangle=M_{jk}|\psi_j\rangle
$$
for a single vector $|\psi_j\rangle$ in momentum $c\alpha_j$.

### A nonzero charged coefficient

Write $H_{j,r}=\sum_{\substack{1\le i\le j\\\mathrm{sheets}}}J_{i,r}$ for the sum of the first $j$ sheet modes. Pair with the charge-$c\alpha_j$ ground-state dual after acting with
$$
 B_j=\left(\prod_{i\in L_j}(-J_{i+1,1})^m\right)
        (H_{j,1}^2-cH_{j,2})^m .
$$
Each untouched gap contributes $c g_i$, and $H_{j,r}$ contributes $c(y^r+w^r)$. Thus the inserted polynomial is $2^m c^{Nm}(yw)^m\prod_{i\in L_j}g_i^m$. After removing the untouched gaps the double large-circle residue has total degree $-2$ in $w,y$ at leading order, so only the leading denominators contribute. The central coefficient of $(w-y)^{2p}$ is $(-1)^p\binom{2p}p$. It follows that
$$
 B_jQ_j|\chi_k\rangle
 =\frac{(-1)^p 2^{m-1}c^{Nm}}{D}\binom{2p}p
   M_{jk}|c\alpha_j\rangle .
$$
For $N=2$ the two endpoints coincide. The same double large-circle coefficient applies directly, with $M_{11}=2$ and $D=1$.

For $n\ge2$, $M$ has first row $(2,1,\ldots,1)$ and the other rows have consecutive entries $-1,1$. Adding successive columns from the right into the preceding column makes the first column $(n+1,0,\ldots,0)^{\mathsf T}$ with remaining diagonal entries one. Thus $\det M=N$. No nonzero combination of the integer periods is killed by every $Q_j$. In particular the limiting average is killed by $Q_2,\ldots,Q_n$ but has $Q_1$ image $N|\psi_1\rangle/n$.

Each same-plane residue annihilates the vacuum and commutes with every Miura mode by the derivative identity. The ordinary Miura vacuum subalgebra therefore intersects this period span only in zero. This proves a charged-sector obstruction to that membership, while all the displayed vectors are present in the free neutral Fock space.

## Iterated ordinary charges

On a product of distinct-radius circles in $z_1,\ldots,z_n$, each $g_i$ winds as its larger endpoint. Keep the integration order of the differential forms ascending. An interior minimum of the radii gives a zero column in the winding matrix, so every logarithmic period vanishes. Otherwise the radii increase to one peak at $k$ and decrease thereafter. The rows for $g_{k-1}$ and $g_k$ coincide. The integral of $\omega_{\widehat h}$ divided by $(2\pi i)^n$ is one for $h=k-1,k$, zero elsewhere. The vertex pairings above determine the period since $\omega_{\widehat h}$ for $1\le h\le n$ are precisely $d\log z$ wedged with the $d\log t_i$ omitting gap $h$.

Set $|\chi_0\rangle=0$. The fixed-order rational product divided by $D$ then gives $(-1)^{k-1}(|\chi_k\rangle-|\chi_{k-1}\rangle)$. In a radial product of the oscillator exponentials with cocycles suppressed, each reversed adjacent pair instead uses $(z_{i+1}-z_i)^{-p}$, contributing $(-1)^p$. There are $k-1$ such pairs. Hence
$$
 Q_k Q_{k-1}\cdots Q_1 Q_{k+1}\cdots Q_n|-c(e_1-e_N)\rangle
 =D(-1)^{m(k-1)}(|\chi_k\rangle-|\chi_{k-1}\rangle).
$$
The same expression holds for every interleaving of the two ordered tails. The total number of nonzero orders is $2^{n-1}$, since moving from the innermost circle outward at each step removes an endpoint of the remaining chain. On this difference basis the previous same-plane result becomes the type-$A_{N-1}$ Cartan matrix.
$$
 Q_j(|\chi_k\rangle-|\chi_{k-1}\rangle)
 =(2\delta_{jk}-\delta_{j-1,k}-\delta_{j+1,k})|\psi_j\rangle .
$$

## Replay

Run `python3 -IB integer.py | cmp - integer.log` with `period.py` beside it. The script expands the full creation polynomials by exact vertex residues, compares every gap monomial through degree $\ell$ with the continued normalized moments, and acts with all nonnegative Miura modes. It computes both screening residues independently by translating each creator $J_{i,-r}$ by $-q(\delta_{ij}-\delta_{i,j+1})w^{-r}$ for $q=c,c'$ and multiplying by the creation exponential at $w$. It checks the full charged vectors and the signed detector matrix for two through five sheets. It also replays every radial ordering directly on the successive charged Fock spaces, including the momentum factor at each insertion.
