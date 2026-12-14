# Abelian tadpoles at every even order

Use the [three-dimensional cycle and sign conventions](fan_sign.md).
Set the superpotential and bare level to zero. An abelian interaction
vertex of charge $q$ carries $q\psi c\phi$.

**Theorem.** Let $n=2h\ge2$. Form a cycle on $0,1,\ldots,n$, with
a spoke from each vertex except $0$ to the root. At source $\lambda$
on vertex $0$ and $-\lambda$ at the root, its bare cycle kernel is
$$
 K_\Gamma=\pi^h\lambda^n T_n,\qquad
 \boxed{\displaystyle T_n=\frac{2^{n-1}n}{(n-1)(2n)!}
                           \binom{n}{n/2}} .                     \tag{1}
$$
For $n=2,4,6,8,10$ the rational factors are
$$
 \frac13,\quad\frac1{630},\quad\frac1{623700},\quad
 \frac1{2043241200},\quad\frac1{16970577624000}.
$$
For an arbitrary finite list of abelian charges $q_i$ the direct
rational operator gives
$$
            \widehat Q_n(B^n)=n!T_n\Big(\sum_i q_i^{n+1}\Big)c_n,
 \qquad c_j=\partial^jc .                                      \tag{2}
$$
Multiply by $(\hbar^2/(16\pi^2))^h$ for the actual order-$n$ term.
All root current moments at positive unit source are strictly positive.
In Section 4 we determine the entire direct image on pure ghosts,
prior to imposing the classical or higher lift conditions.

## 1. Conditioning at the unspoked vertex

Let $A_1,A_{n+1}$ run outwards from $0$ to $1,n$ respectively,
$A_i$ from $i-1$ to $i$ for $2\le i\le n$, and $B_i$ from $i$
to the root for $1\le i\le n$. In this calculation the same symbols
denote resistances. Use edge order
$$
        A_1,A_2,B_1,A_3,B_2,\ldots,A_n,B_{n-1},A_{n+1},B_n .
$$
Let $U$ be the Kirchhoff polynomial in the convention of products
over omitted edges. Let $F$ be the corresponding polynomial over
spanning two-forests separating $0$ and the root. Thus if $L$ is
the grounded Laplacian with only the root deleted and $H$ is the
inverse after also deleting $0$,
$$
 U=\det L\prod_e t_e,\quad F=\frac{\prod_e t_e}{\det H},
 \quad \Phi_0=\lambda F/U,\qquad \Phi_i=\Phi_0 d_i,\qquad
 d_i=\frac{H_{i1}}{A_1}+\frac{H_{in}}{A_{n+1}} .
$$
Here $t_e$ runs over all resistances and $\Phi$ solves the nodal
equations. The two determinant formulas follow by expansion in
incidence minors, and the potential formulas by elimination at $0$.

We claim the projective density in this edge order is
$$
 \boxed{\displaystyle
  \frac{(n-1)!!}{2^h}\lambda^n
     \frac{(F\prod_{i=1}^n B_i)^{h-1}}{U^{n+1/2}} .}               \tag{3}
$$
Use [Gaussian pairing in the cycle forms](../../../notes/reviews/2026-12-13-d4fan.md#direct-endpoint-integral)
with potential $Z$ of covariance $L^{-1}/2$. Put $X_i=Z_i-d_iZ_0$.
These residuals are independent of $Z_0$ with covariance $H/2$.
Use cycles $A_i+B_i-B_{i-1}$ for $2\le i\le n$ and
$A_1+B_1-A_{n+1}-B_n$. Group each Gaussian form with its holomorphic
form, costing $(-1)^{\binom n2}$. The interior paired coefficients
in $d\log(A_i/B_{i-1}),d\log(A_i/B_i)$ are
$$
                     D_i=X_i\Phi_{i-1}-X_{i-1}\Phi_i .
$$
Fix $B_n=1$. Modulo those log forms every $d\log B_i$ vanishes.
The remaining coefficient in $d\log A_1,d\log A_{n+1}$ is
$$
 D_0=X_1(\Phi_0-\Phi_n)-X_n(\Phi_0-\Phi_1).
$$
Moving $d\log A_1$ past the $2n-2$ interior forms costs no sign.
The interior log Jacobian is block upper triangular with diagonal
blocks of determinant one. Omission of the last time has positive
radial-first sign.

By tridiagonal inversion $H_{ij}=g_i h_j$ for $i\le j$ with
$g_{i-1}h_i-g_i h_{i-1}=-A_i$, as follows by solving from each
end and using the unit jump of the Green equation. In particular
$$
 H_{1n}=A_1 A_{n+1}\frac{\prod_i B_i}{F}
$$
by the endpoint cofactor. Substitution gives for $2\le i<j\le n$
$$
 \mathbb E[D_i D_j]=
 -\frac{\Phi_0^2 H_{1n} A_i A_j}{2 A_1A_{n+1}},
 \qquad
 \mathbb E[D_i D_0]=-\frac{\lambda\Phi_0 H_{1n} A_i}{2}.
$$
For the last identity the pairings with $X_1,X_n$ are
$-\Phi_0 H_{1n} A_i/(2A_{n+1})$ and
$+\Phi_0 H_{1n} A_i/(2A_1)$. Use the source equation
$(\Phi_0-\Phi_1)/A_1+(\Phi_0-\Phi_n)/A_{n+1}=\lambda$.
Every matching of the $n$ forms has the same product, with sign
$(-1)^h$ canceling the grouping sign. With the cycle prefactor
$U^{-3/2}$ and the log Jacobian $1/\prod_e t_e$, the result is
$$
 \frac{(n-1)!!}{2^h}
 \frac{\lambda\Phi_0^{n-1} H_{1n}^h}
 {U^{3/2}(A_1A_{n+1})^h\prod_i B_i},
$$
which gives (3). This also proves the sign pointwise.
At $\lambda=1$, all spoke currents $\Phi_i/B_i$ are positive and
sum to one. All polynomial current insertions on the spokes are
therefore integrable once (1) is proved, with strict positivity
for each monomial.

## 2. A chain of ordinary Newton kernels

Pass to conductances $a_i=1/A_i,b_i=1/B_i$, and set
$q=U/F$, the effective conductance between $0$ and the root.
In this section the letter $q$ denotes only this scalar. Set
$\lambda=1$. Projective inversion in the positive orthant uses
the product of the ordinary one-variable Jacobians on a fixed
edge chart. Substitution in (3), with $d=n+3$, gives the coefficient
$$
 \frac{(n-1)!!}{2^h}
  (\det H)^{d/2} q^{-n-1/2}
      \prod_{i=1}^{n+1}a_i^{h-1/2}\prod_{i=1}^n b_i^{1/2}.
$$
For example $F=(\det H)^{-1}\prod_e t_e$ and $U=qF$, so the power
of $F$ is $-h-3/2$. Free the common scale by replacing $q^{-n-1/2}$
by $e^{-q}/\Gamma(n+1/2)$ and integrating over every conductance.
The scale integral is exactly the gamma integral since $q$ is
homogeneous of degree one.

Place $x_0=x_{n+1}=e$, a fixed unit vector in $\mathbb R^d$, and
the root at the origin. By completion of squares,
$$
 (\det H)^{d/2}e^{-q}=
 \int\prod_{i=1}^n\frac{d^dx_i}{\pi^{d/2}}
 \exp\left[-\sum_{i=1}^{n+1} a_i|x_i-x_{i-1}|^2
           -\sum_{i=1}^n b_i|x_i|^2\right].
$$
The constant at the minimum is the electrical energy $q$.
Tonelli's theorem now gives the positive scalar integral
$$
 K_\Gamma=
 \frac{(n-1)!!}{2^h}
 \frac{\Gamma(h+1/2)^{n+1}\Gamma(3/2)^n}{\Gamma(n+1/2)}
 \int\prod_{i=1}^n\frac{d^dx_i}{\pi^{d/2}|x_i|^3}
      \prod_{i=1}^{n+1}\frac1{|x_i-x_{i-1}|^{d-2}} .             \tag{4}
$$

## 3. Harmonic sum

Put $\mu=(d-2)/2=(n+1)/2$ and $|x_i|=e^{z_i}$ with
$z_0=z_{n+1}=0$. At adjacent unequal radii, expansion of the
Newton kernel in spherical harmonics of degree $\ell$ with sphere
probability measure gives the multiplier
$$
 \frac{\mu}{\mu+\ell}
 e^{-\mu(z_i+z_{i-1})-(\mu+\ell)|z_i-z_{i-1}|}.
$$
Indeed the Gegenbauer generating function gives factor
$(r_</r_>)^\ell/r_>^{2\mu}$ times the zonal polynomial
$C_\ell^\mu$. Its value at one is $(2\mu)_\ell/\ell!$, where
$(a)_k$ denotes the rising factorial. The dimension of the harmonic
space is
$$
 d_\ell=\binom{d+\ell-1}{\ell}-\binom{d+\ell-3}{\ell-2}
       =\frac{(2\ell+n+1)(\ell+1)_n}{(n+1)!} ,
$$
with the second binomial zero for $\ell<2$. The rotation-invariant
sum of products over an orthonormal basis has diagonal value
$d_\ell$, giving the displayed multiplier by division. The fixed
radii give absolute convergence since the adjacent ratios are
strictly below one outside a null set. Angular integration thus
leaves one harmonic degree along the path, with endpoint factor
$d_\ell$ since both ends equal $e$. All remaining summands are
nonnegative.

The radial Jacobian after the path and spoke powers is
$(2/\Gamma(d/2))^n\prod_i e^{-z_i}dz_i$. For $L=\mu+\ell$
the remaining integral per degree is
$$
 \begin{aligned}
 R_\ell&=\int_{\mathbb R^n}
    e^{-\sum_i z_i-L\sum_{i=1}^{n+1}|z_i-z_{i-1}|}\prod_i dz_i\\
 &=\frac1{2\pi}\int_\mathbb R
   \prod_{j=-h}^{h}\frac{2L}{L^2-(j+i\xi)^2}\,d\xi\\
 &=(2L)^{n+1}\binom{2n}{n}\frac1{(2\ell+1)_{2n+1}} .
 \end{aligned}                                                  \tag{5}
$$
For the second line use the $n+1$ increments with sum zero.
The exponent $-\sum_i z_i$ assigns weights $-n,\ldots,0$
to the increments, shiftable to $-h,\ldots,h$.
Since $L>h$ every bilateral transform converges. Fourier inversion
of the convolution at zero gives the integral. With $a=\ell+1/2$,
the denominator product is $|(a+i\xi)_{n+1}|^2$.
By the beta integral $1/(a+i\xi)_{n+1}$ is the Fourier transform
of $e^{-at}(1-e^{-t})^n/n!$ on $t>0$. Parseval gives the last line.

After canceling the angular multipliers with $(2L)^{n+1}$, the
remaining sum is
$$
 \begin{aligned}
 \sum_{\ell\ge0}\frac{d_\ell}{(2\ell+1)_{2n+1}}
 &=\frac1{2^{2n+1}(n+1)!}
  \sum_{\ell\ge0}\left(\frac1{(\ell+1/2)_n}
                     +\frac1{(\ell+3/2)_n}\right)\\
 &=\frac{n}{2^{2n+1}(n+1)!(n-1)(1/2)_n}.
 \end{aligned}
$$
The second line telescopes by differencing $1/(a)_{n-1}$.
In particular the integral is finite for $n\ge2$.
Multiply this last value by the prefactor of (4) and
$(2/\Gamma(d/2))^n(n+1)^{n+1}\binom{2n}{n}$.
Using $\Gamma(k+1/2)=\sqrt\pi\,(2k)!/(4^k k!)$ gives (1).

## 4. Exact direct image on ghost words

At zero level and zero superpotential consider any number of abelian
chiral multiplets. The relative sector has all individual flavours
zero and only ghosts $c_j$ with $j\ge1$. Fix even order $n=2h\ge2$
and use inputs with exactly $n$ dual fields $B,\psi$, counting all
derivatives. The output is automatically a pure ghost, since the
operator preserves flavour and lowers the dual count by $n$.

If every charge is zero the image is zero. Otherwise the image is
the exterior ideal generated by
$$
 \{c_i c_j:h\le i<j\},\qquad
 \{c_k:k\ge n\}\quad\text{if }\sum_iq_i^{n+1}\ne0 .               \tag{6}
$$
The first set is present whenever at least one charge is nonzero.
When the indicated charge sum vanishes, omit the second set.
The assertion holds spin by spin. In the absolute neutral sector
one adjoins a spectator $c_0$ as well.

For the cycle to yield ghosts all spokes must consume $B$.
With charge $q_i$ the two matter orientations carry the same
factor $q_i^{n+1}$. In the edge order of Section 1, number the
odd letters at vertex $j$ by $2j,2j+1$ for $\psi,c$ respectively.
One direction gives the ordered list starting with $2$, followed
by $(2j,2j-1)$ for $j=2,\ldots,n$ and then $0,2n+1,1$.
It has $5n-2$ inversions. The opposite gives $0,2,3,\ldots,2n+1,1$
with $2n$ inversions. Thus the two positive signs cancel the
reflection divisor. The $n!$ choices of root assignments yield
(2). A marked word emits $c_{n+\sum d_j}$ by homogeneity, still
with the common charge sum. To get every higher single ghost,
differentiate (2), using [current conservation](derivatives.md#why-differentiation-propagates-the-actual-arrow).

On a fan both end spokes must consume the matter pair. Only one
flavour participates. The surviving ghosts have orders at least
$h$ by the [density factor](../../../notes/reviews/2026-12-13-d4fan.md#direct-endpoint-integral).
This proves necessity since these are the two allowed shapes.
For sufficiency choose any charged flavour of charge $q$. With $d$
extra derivatives use the inputs
$$
       \partial^{d-s}\big(B^{n-1}(\partial^s\phi)\psi\big),
           \qquad 1\le s\le d,\quad s\ \text{odd}.
$$
Write $Aa+Db$ for the left spoke current at the two endpoint
sources $a,b$. In the [fan conventions](fan_sign.md#3-the-two-step-matching)
the coefficient polynomial, with $a^i b^j$ read as $c_i c_j$, is
$$
 -q^{n+1}(n-1)!\,\frac{2^n}{(n+1)(n!)^2}\,
 (ab)^h(a+b)^{d-s}\,\mathbb E_n[(Aa+Db)^s] .
$$
Here the derivative on the whole word acts by $a+b$.
Taking the antisymmetric part under $a\leftrightarrow b$ gives
the same ghost polynomial. Its exact vanishing order at $a+b=0$
is $d-s$. Indeed at $(a,b)=(1,-1)$ the last factor after
antisymmetrizing is $\mathbb E_n[(A-D)^s]>0$. The potential of
the left endpoint is strictly positive for these sources since
the grounded Green column for a unit source there has strict
maximum there, and the Green matrix is symmetric. All resistances
are positive. Thus the displayed polynomials are independent.
There are $\lfloor(d+1)/2\rfloor$ of them, exactly the dimension
of the degree-$d$ antisymmetric polynomials after removing
$(ab)^h$. This proves surjectivity onto the pair span.
Right multiplication by arbitrary spectator ghosts commutes
with the operators. This proves (6).

These are **direct cochain** images. The
[two-loop vanishing on classical cycles](pure_all.md)
for at least two charged species shows why (6) need not persist
on later pages.

## Checks

The [replay](tadpole.py) compares (3) to the original cycle
Pfaffian using every omitted time at three positive points with
unequal resistances at $n=2,4,6$. It also enumerates the forests
in (3) directly against all 55 numerator terms of the
[archived order-four integral](../../taxonomy/higher-order-completion/tadpole_moments.json).
The Fourier integral in (5) is checked by residues at five
degrees per order, and both the telescoping difference and the
gamma prefactors are checked exactly at each even order through
forty. The [receipt](tadpole.json) records the inversion counts
and (1) after removal of the source and $\pi^h$. Its last rows
give the fan moments $\mathbb E_n[(A-D)^s]$ for odd $s=1$ through
$9$ in increasing order.

~~~sh
python3 -B tadpole.py | cmp - tadpole.json
~~~
