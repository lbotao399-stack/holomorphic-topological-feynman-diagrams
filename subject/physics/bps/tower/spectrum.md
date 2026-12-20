# All graviton powers in the SU(2) BMN complex

Use the derivative-free relative sector of [the boundary theory](../BPS.md).
At fixed length $Y$ the cohomology means the kernel of $\widetilde Q_0$
modulo its image from length $Y-1$. The differential preserves both
jet counts, so the same classical quotient is obtained inside the
full relative complex.

**Even $Y$.** Restriction to simultaneous Cartan matrices identifies
the cohomology algebra in these lengths with the algebra generated
by the restrictions of the following 17 traces. With $x_{jk}$ the
fermion of flavour $i$ for cyclic $(i,j,k)$, take the six symmetric
$\operatorname{tr}(x_i x_j)$, the eight traceless entries of the
scalar–fermion pairing matrix, and the three
$(w_2)^i=\operatorname{tr}(x_i x_{123}-x_{ki}x_{ij})$.
Traceless entries here mean the six off-diagonal entries and two
independent differences of diagonal entries. [Proof](chart.md).

**Odd $Y$.** There is no cohomology below length seven. A basis at
$Y=7+2n$, $n\ge0$, consists of

$$
 \big((w_2)^1\big)^{r_1}
 \big((w_2)^2\big)^{r_2}
 \big((w_2)^3\big)^{r_3}
 L_{i_k}\cdots L_{i_1} O_m,\qquad
 m+r_1+r_2+r_3=n,\qquad 1\le i_1<\cdots<i_k\le3 ,
$$

where all exponents and $m$ are nonnegative and the empty translation
is allowed. The [primary and odd translations](README.md) are in the
ordered component convention of this repository. The $i$th charge
is $4+2m+n-m+r_i$ plus one if slot $i$ occurs. In particular

$$
 \dim H(Q_0)_{7+2n}
 =8\sum_{\substack{0\le m\le n\\\mathrm{excitations}}}
       \binom{n-m+2}{2}
 =8\binom{n+3}{3}.
$$

The odd-length part is a free module over the three graviton
variables. Its square is zero. Indeed every odd-length invariant
vanishes on the Cartan by the Weyl reflection, and the product
has even length. This also applies to products of two arbitrary
descendants with any number of graviton factors.

[Choi et al., (3.11), (3.35)](https://arxiv.org/pdf/2304.10155v4)
give the signed index and the core operators.
[Gadde et al., (3.41)](https://arxiv.org/abs/2506.13887)
discuss the interpretation of the denominator as arbitrary powers
of the heaviest graviton. The calculation here counts actual
classes at each length, including both fermion parities.

## The trace contraction

Let $g$ be the [propagator metric](ward.md), $-2$ times the
fundamental trace. For each cyclic $(i,j,k)$ act with the following
constant-coefficient operator on the derivative-free polynomials.
Odd derivatives are left derivatives, the right one acts first.

$$
 \Delta_i=-2g^{AB}\left(
 \frac{\partial}{\partial x_i^A}
 \frac{\partial}{\partial x_{123}^B}
 -
 \frac{\partial}{\partial x_{ki}^A}
 \frac{\partial}{\partial x_{ij}^B}\right).
$$

The factor $-2$ converts the inverse metric into the inverse trace.
Denote multiplication by a graviton by the same symbol as its
polynomial. Let $E^j{}_i$ replace an index $i$ by $j$ in each
ordered subset with its exterior sign. A duplicate gives zero.
For $i=j$ the derivation counts occurrences of $i$. Then

$$
 [\Delta_i,\widetilde Q_0]=0,\qquad
 [\Delta_i,(w_2)^j]=E^j{}_i .
$$

For the first commutator the order is at most two. It kills the unit,
so testing on letters and pairs proves the identity by the iterated
product rule. For the second the order is at most one. The scalar
and fermion contractions on the unit cancel. [Exact expansion](spectrum.py)
tests 21 letters and 222 admissible pairs for each first commutator
and 22 inputs for each second commutator. In particular the mixed
sign is tested on twelve nonzero cancellations per slot.
All operators here preserve gauge invariance.

Take a class of positive $i$th degree $h$. Each application of
$\Delta_i$ lowers that degree by two. If $r$ is the largest power
with nonzero result, then $0\le 2r\le h$. Commuting $r+1$ copies
through multiplication gives

$$
 \Delta_i^{r+1}\big((w_2)^i V\big)
 =(r+1)(h-r)\Delta_i^r V\ne0 .
$$

Thus multiplication by any power of $(w_2)^i$ is injective in
positive $i$th degree. Every nonconstant homogeneous class has
some such slot. The unit stays nonzero after localization by
Cartan evaluation. Decomposing by the three charges shows that
the joint map to the three localizations is injective. This is the
only input from this section used in [the even calculation](chart.md).

## Independence in odd length

The triple translate $L_3L_2L_1 O_m$ is nonzero for every $m$ by
[the diagonal coefficient](README.md#testing-the-last-descendant).
It is a flavour singlet for $SL(3)$ and has positive degree in
each slot. The degree-$r$ polynomials in the three graviton variables
are an irreducible symmetric power. Indeed the weight monomials are
distinct and replacing one index at a time connects them all.
Multiplication by the triple translate has zero kernel on this
space, since it is equivariant and the pure first power
$\big((w_2)^1\big)^r$ has nonzero image.

In a putative relation fix $n$ and total degree
$\deg_\theta=12+4n+2m+k$. Choose the smallest $k$ present and any
one of its slot sets. Apply the translations in the complementary
slots. All terms with more slots vanish, as do all other sets of
the same size, since translations anticommute and kill each graviton.
The chosen $k$ fixes $m$. Independence of the triple products
forces all the coefficients for this set to vanish. Iteration proves
independence without assuming anything about the index.

## Completeness from the Weyl integral

Use $x=t^2$ of the equal-fugacity specialization in
[Choi et al., (3.8)](https://arxiv.org/pdf/2304.10155v4), so a word
has weight $x^{\deg_\theta}$ and sign $(-1)^{\deg_\theta-Y}$.
Each coefficient is a finite Euler characteristic. Let $z$ be
the fugacity of the positive adjoint root. The zero weight and
the two roots give the full index as the sum of the residues at
$z=x,x^3$ of

$$
 \frac{1-z}{z}
 \prod_{\substack{\nu\in\{-1,0,1\}\\\mathrm{adjoint\ weights}}}
 \frac{(1-x^2 z^\nu)^3}{(1-x z^\nu)^3(1-x^3 z^\nu)} .
$$

Indeed weight zero minus weight one counts singlets. For $0<|x|<1$
the indicated poles have orders three and one, and the negative
root cancels the pole at zero. The series at $x=0$ is the formal
index.

For the even-length part use the [leading Cartan monomials](chart.md#leading-cartan-monomials).
Here $r,c,k$ count field strengths, extra scalar pairs and fermions,
respectively. There are $r+2c+k$ scalar factors. The missing trace
at $k=1,r=c=0$ contributes the correction $+x^3$. Thus

$$
 I_{\mathrm{even}}=x^3+
 \sum_{\substack{0\le k\le3\\\mathrm{fermions}}}
 (-1)^k\binom3k
 \sum_{\substack{r,c\ge0\\\mathrm{field\ strengths,\ scalar\ pairs}}}
 \binom{r+2c+k+2}{2}x^{4r+2c+3k}.
$$

To evaluate the inner sum apply
$(u\partial_u+2v\partial_v+k+1)(u\partial_u+2v\partial_v+k+2)/2$
to $1/((1-u)(1-v))$, then put $u=x^4,v=x^2$.
[Exact rational subtraction](spectrum.log) gives

$$
 I_{\mathrm{full}}-I_{\mathrm{even}}
 =-\frac{x^{12}(1-x)^3}{(1-x^4)^3(1-x^6)} .
$$

The displayed independent odd-length states give exactly this
series. At each fixed power of $x$ **all** odd lengths have the
same sign. No extra class can cancel another one. This proves the
basis at every length and hence at every flavour weight.

## Quantum consequences

Each of the 17 even generators is closed to all orders. On the
scalar pair the first fan lacks three odd indices. On the
scalar–fermion pair only the diagonal survives that selection,
and the three diagonal anomalies are equal by cyclic symmetry.
The graviton calculation is [direct](descendants.py). Higher fans
on a pair vanish. Use the [quantum product](../../../foundations/bv/marked/product.md)
to lift products of these classes. Apply the same product to the
[completed threshold multiplet](README.md#independence-and-survival).
No positive-order incoming differential reaches a derivative-free
class. In particular at each $Y=7+2n$ the $m=0$ part gives
$8\binom{n+2}{2}$ independent all-order survivors.
This concerns leading terms without derivatives in the four-dimensional
theory. The [one-loop obstruction](ward.md) to the excited cores
takes values in the full jet complex. The [two-graviton calculation](dressing.md)
determines its rank on all the above basis states. At exactly two
gravitons the [second differential](second.md) lifts every excitation
above threshold.

Run `python3 spectrum.py` here with `python-flint` and `sympy`.
[Record](spectrum.log).
