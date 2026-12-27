# A six-loop translation on a single M2 line

Take $K\ge2$ and $\epsilon_1=\hbar/(4\pi^2)\ne0$ on either
$e=0$ branch. Use the [scalar transformations](outer-action.md)
$D_f$ of the traceless currents. In the [outer algebra](derivations.md)
their bracket has the Moyal parameter $\epsilon_1$.
On a defining or dual defining line the **same transformations**
close with Moyal parameter $-K\epsilon_1$.
The difference can be measured one loop order at a time.

## Isolating a single order

For odd $n\ge1$ use the following component of the commutator.
The sum pairs two polynomial representations of the rotation
group into a doublet. In the outer algebra it gives
$$
 \boxed{\displaystyle
 \sum_{\substack{0\le i\le n\\\mathrm{rotated\ modes}}}
 (-1)^i\binom ni
 [D_{z^{n-i}w^i},D_{z^i w^{n+1-i}}]
 =\frac{(n+2)!}{2^n}\epsilon_1^{n-1}D_w .}                       \tag{1}
$$
Here $D_w=-\partial_z$ on the polynomial labels.
Indeed the polynomial tensor of the two inputs is
$(z_1w_2-w_1z_2)^n w_2$. Acting once gives
$$
 \begin{aligned}
 &(\partial_{z_1}\partial_{w_2}-\partial_{w_1}\partial_{z_2})
 \big((z_1w_2-w_1z_2)^n w_2\big)\\
 &\hspace{2em}=n(n+2)(z_1w_2-w_1z_2)^{n-1}w_2.
 \end{aligned}
$$
After restriction to equal arguments the only surviving derivative
order is $n$. The multiplier at that order is
$\epsilon_1^{n-1}/(2^{n-1}n!)$ and the derivative gives
$n!(n+2)!w/2$. This proves (1) and cancels all lower terms at once.

## Measurement on a line

On the [oscillator module](oscillators.md) put
$[p,q]=\beta$ and let $\operatorname{Sym}$ take the average
of all orders. The unscaled letter $t(f)$ acts by
$\operatorname{Sym}(f(p,q))/\beta$. Consequently $D_f$ descends
to commutation with this operator on the represented traceless
algebra, even if the independent central modes were chosen separately.
This uses the unscaled oscillator representation only for its
traceless restriction. The Weyl product gives
$$
 e^{ap+bq}e^{cp+dq}
 =e^{\beta(ad-bc)/2}e^{(a+c)p+(b+d)q}
$$
for commuting coefficients $a,b,c,d$. Subtracting the reverse
order proves that the left side of (1) acts exactly with
$\epsilon_1$ replaced by $\beta$ on its right side.

The [finite-colour list](modules.md#a-single-finite-colour-type)
gives $\beta=-K\epsilon_1$ on a nontrivial single finite colour
type. Apply the **left side minus the right side** of (1) in
the canonical divided-commutator representatives to $T_{1,0}(X)$.
The result on the line, expressed in units of $T_{0,0}(X)$ for
traceless $X$, is

| $n$ | Loop order | Coefficient |
|---:|---:|---:|
| 3 | 2 | $-15(K^2-1)\epsilon_1^2$ |
| 5 | 4 | $-\tfrac{315}{2}(K^4-1)\epsilon_1^4$ |
| 7 | 6 | $-2835(K^6-1)\epsilon_1^6$ |
| 9 | 8 | $-\tfrac{155925}{2}(K^8-1)\epsilon_1^8$ |

The two sides coincide in the outer quotient. This difference
measures their inner discrepancy in a fixed physical realization.
For the additional infinite-dimensional highest weights with
$\beta=\epsilon_1$ in the [full list](highest.md#list) every such
difference vanishes. There the entire canonical Moyal Lie identity
holds on the represented traceless algebra.

## Can every discrepancy vanish for locally finite colour?

No, unless every traceless current vanishes. Here locally finite
means each vector lies in a finite-dimensional subrepresentation
of the constant colour algebra. Arbitrarily many colour types
and arbitrary multiplicities are allowed. Test vanishing by first
applying each derivation identity to the traceless currents and
then representing the result. No invariance of an arbitrary
representation kernel under $D_f$ is assumed.

If the cubic discrepancy $[D_{z^3},D_{w^3}]-9D_{z^2 w^2}$
vanishes on all those tests, the [triangle identity](outer-action.md)
makes the constant Casimir $C_2$ commute with every current.
Local finiteness and complete reducibility decompose the module
as an algebraic sum of isotypic components. Every current carries
adjoint colour. Thus a nonzero transition from highest weight
$\lambda$ to $\mu$ requires the $\mu$ representation in the tensor
product of the $\lambda$ representation with the adjoint.

For clarity, a highest vector of this tensor product has nonzero
projection to the highest line of the first factor tensored with
the second factor. Take a maximal weight in its first-factor
support. Every simple raising operator must kill the corresponding
first-factor component, since cancellation would require a larger
weight in that support. It follows that $\mu-\lambda$ is zero
or an adjoint root. In the latter case exchange the names if
necessary and take $\mu-\lambda$ to be the positive root moving one
box from row $j$ to row $i<j$. In sum-zero coordinates the
[Casimir formula](outer-action.md#two-defining-lines) gives
$$
 C_2(\mu)-C_2(\lambda)=2(\lambda_i-\lambda_j+j-i+1)>0.
$$
Thus every current preserves every isotypic component.

On each nontrivial one the [oscillator calculation](modules.md)
now applies. Already the second test
$$
 \left([D_{z^3},D_{w^4}]-12D_{z^2w^3}-6\epsilon_1^2 D_w\right)
 T_{1,0}(X)
 =-6(K^2-1)\epsilon_1^2T_{0,0}(X)
$$
in that representation rules out strict closure. Directly,
[GRZ (A4)](https://arxiv.org/pdf/2309.16929v3#page=9) gives
the inner generator on this component as
$-6\epsilon_1(K-1/K)q$. Commuting with $p$ gives the displayed
sign. On the trivial components equivariance forces every traceless
current to vanish.

This result concerns the canonical $D_f$. The separate
[filtered obstruction](no-lift.md) allows changes by inner
derivations on the universal algebra. For two defining lines
the [rotation singlets](pair-spectrum.md) measure both their
colour exchange and their angular excitation.

The [exact checks](scalar_response.py) compare the individual
bidifferentials in (1) with the pure brackets and verify the
single-line response by direct oscillator multiplication.
