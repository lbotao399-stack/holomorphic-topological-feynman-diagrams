# Every first current on the abelian tadpole

Use the [edge orientation and bare kernel](tadpole.md) at even order
$n=2h\ge2$. Take source one on the unspoked vertex $0$. Divide each
first current integral by the bare scalar $\pi^h T_n$. Then the
mean on spoke $j$ from vertex $j$ to the root is
$$
 \boxed{\displaystyle
 p_j=\frac{3}{2n+1}
     \left(1-\frac{2(n-1)j(n+1-j)}{n(n+1)(n+2)}\right)},
 \qquad 1\le j\le n .                                      \tag{1}
$$
The two edges directed out of $0$ each have mean $1/2$.
The mean from $i$ to $i+1$ for $1\le i<n$ is
$1/2-\sum_{j=1}^i p_j$, by conservation. Thus only the central
edge has zero mean. At source $\lambda$, multiply the stated
means by $\pi^h T_n \lambda^{n+1}$ to recover the original
first moments. For example the spoke means at order six are
$(69,59,54,54,59,69)/364$.

## One marked vertex

Use the Gaussian representation of [the scalar integral](tadpole.md#2-a-chain-of-ordinary-newton-kernels)
in dimension $d=n+3$, with common endpoint $e$ of norm one.
The source-one current through spoke $j$ is $b_j d_j/q$ in the
notation there. At fixed conductances, the Gaussian mean of
$e\cdot x_j$ is $d_j$. Absorb $q^{-1}$ by increasing the common
scale gamma argument from $n+1/2$ to $n+3/2$, and $b_j$ by raising
the spoke argument $3/2$ to $5/2$. Consequently the insertion
in the scalar integral is exactly
$$
             \frac{3}{2n+1}\frac{e\cdot x_j}{|x_j|^2}.
$$
Use angular integration first. Bounding the marked insertion
by an inverse radius before the angular integral would reach
the bilateral convergence limit at harmonic degree zero.
The justification for the stated integration order is given below.

Put $\mu=(n+1)/2$. The polar angle at $j$ contributes multiplication
by $t=e\cdot x_j/|x_j|$. The Gegenbauer recurrence
$$
 2(\ell+\mu)t C_\ell^\mu(t)
  =(\ell+1) C_{\ell+1}^\mu(t)+(\ell+2\mu-1)C_{\ell-1}^\mu(t)
$$
has only two adjacent degrees. If the first $j$ links have
degree $\ell$ and the last $n+1-j$ have degree $\ell+1$,
the angular multiplicity is
$$
 d_\ell\frac{\ell+2\mu}{2(\ell+\mu)}
          =\frac{(\ell+1)_{n+1}}{(n+1)!},
$$
using the dimension and normalized zonal polynomials from the
[bare sum](tadpole.md#3-harmonic-sum). The reverse transition
has the same multiplicity and is obtained by replacing $j$ by
$n+1-j$.

For the increasing transition put $a=\ell+1/2$. On link $i$
the exponential decay coefficient of the log increment is
$L_i=\ell+\mu+\mathbf1_{\{i>j\}}$, with linear exponent
$w_i=-h+i-1+\mathbf1_{\{i>j\}}$ after including the extra
inverse radius at $j$ and shifting all weights by a constant.
One has $L_i>|w_i|$. The products of $2L_i$ cancel the same
angular denominators as in the bare integral. The decreasing
list $L_i-w_i$ ranges from $a+n$ to $a$ and the increasing list
$L_i+w_i$ ranges from $a$ to $a+n+2$ omitting $a+j,a+j+1$.
The remaining Fourier integral is therefore
$$
 \begin{aligned}
 &\int_\mathbb R
 \frac{(a+j+i\xi)_2}{(a+i\xi)_{n+3}(a-i\xi)_{n+1}}
        \frac{d\xi}{2\pi}\\
 &\quad =\frac{\binom{2n}n}{(2a+2)_{2n+1}}
       +\frac{2j\binom{2n+1}n}{(2a+1)_{2n+2}}
       +\frac{j(j+1)\binom{2n+2}n}{(2a)_{2n+3}} .
 \end{aligned}
$$
This follows from $(x+j)_2=(x)_2+2jx+j(j+1)$ and the two
beta transforms of (5) in the bare proof.

## The telescoping sums

Write $(a)_k$ for the rising factorial and let
$$
 U_k=(1/2)_n\sum_{\ell\ge0}\frac{(a)_k}{(a)_{n+2}},
 \qquad a=\ell+1/2 .
$$
For $k=0,1,2$, cancel the numerator and difference the shorter
factorial to obtain
$$
 U_0=\frac{2}{(n+1)(2n+1)},\quad U_1=\frac1{n(2n+1)},\quad
 U_2=\frac3{2(n-1)(2n+1)}.
$$
Multiply the Fourier integral by the angular multiplicity.
The factor $(\ell+1)_{n+1}$ cancels from $(2a)_{2n+3}$
by duplication. In units of
$\binom{2n}n/(2^{2n+3}(n+1)!(1/2)_n)$ the sum is
$$
 W(j)=4U_2-2U_1+4j\frac{2n+1}{n+1}U_1
                    +2j(j+1)\frac{2n+1}{n+2}U_0 .
$$
Restoring the reverse transition and dividing by the bare sum gives
$$
 p_j=\frac3{2n+1}\frac{n-1}{4n}\big(W(j)+W(n+1-j)\big).
$$
This simplifies to (1).

## Order of integration

The marked angular average is nonnegative at fixed radii even
before integrating the conductances. Indeed expand each angular
Gaussian factor $\exp(2a_i r_i r_{i-1}\omega_i\cdot\omega_{i-1})$
in harmonics, where $r_i=|x_i|$ and $\omega_i=x_i/r_i$. The
degree multipliers are nonnegative. This follows directly by
expanding the exponential in powers of the dot product since
each power is the Gram kernel of tensor powers of unit vectors.
The product expansion converges absolutely at fixed parameters,
for example by bounding each positive zonal kernel by its diagonal
and summing at the diagonal. The adjacent multiplicities above
are positive. Thus the Gaussian mean can be computed by angular
integration first at each fixed conductance and the nonnegative
angular averages can be integrated by Tonelli. At fixed generic
radii the conductance integrals may also pass through the angles
by absolute convergence since adjacent radii differ. This yields
the displayed Newton computation. It avoids assuming absolute
integrability of the signed marked scalar integrand.

The [script](tadpole_first.py) checks the symbolic simplification,
current conservation, upper and lower residue sums at 330 choices
of order, spoke and harmonic degree, and all nine original first
moments in the
[order-four archive](../../taxonomy/higher-order-completion/tadpole_all_edges.json).
The [receipt](tadpole_first.json) gives the first half of each
symmetric list of spoke means through order twenty.

~~~sh
python3 -B tadpole_first.py | cmp - tadpole_first.json
~~~
