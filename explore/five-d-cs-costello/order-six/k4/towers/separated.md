# Nonzero moments for separated sources

Consider the six graphs at every even $L=2h+4$ for which the two
ordinary sources lie on *distinct* edges. The [three placements](classification.md)
are numbered 3, 4 and 5. The arm on $03$ has $k=2h+1$ layers, with
both sources on the same terminal path or one on each path. Use
[the normalized coordinates](../base.md) for the four sources, with
third source $(c,d)$. Write $r,s$ for the ordinary tails, $X$ for the
product of the arm fractions and $z=X(m_1-m_2)$ for the transverse
offset. Set $Z=T_2 z$ and $N=UZ\Phi$ as in the [core calculation](README.md).

**Claim.** All three unsplit bare kernels are nonzero polynomials
at every order in this family. For even $h$ the same holds for
all three split bare kernels. For odd $h$ all three split graphs
have nonzero first-current polynomials. For this last parity the
Bernstein argument below treats the bare polynomial of placement
4, and [the other two sign proofs](exceptional.md) treat placements
3 and 5. Consequently all six bare polynomials are nonzero.

## The quadratic coefficient

Take the two fixed polynomials $a,b$ in the [core formula](core.py).
The entire $d^2$ coefficient comes from $a$. With ordinary source
slots $i,j$ numbered from zero, the exact identities are
$$
 [d^2]a=\sigma T_iT_j T_2^4 z^2(\partial_{T_2}U) N,\qquad
 \deg_d a=2,\quad \deg_d b=\deg_d N=0 .
$$

| Placement | $i,j$ | $\sigma$ |
|---|---|---:|
| 3 | 3, 5 | 1 |
| 4 | 1, 5 | −1 |
| 5 | 1, 4 | 1 |

The [polynomial check](separated.py) multiplies the exterior
products over the integers, collects this coefficient and subtracts
the displayed factorization. It also divides $N$ by $c$ and checks
that the quotient is affine in $r,s$ with no other offset or source
dependence. At $r=s=1/2$ twice its value is a sum of respectively
four, eight and seven distinct monomials in the positive times
with strictly negative coefficients. The [receipt](separated.json)
gives those polynomials explicitly.

After multiplication by $N^h/Z^{h+1}$ and the arm factor
$(m_1-m_2)^k$, the indicated coefficient has constant sign factors
times
$$
 (m_1-m_2)^{h+2}(N/c)^{h+1}
$$
for the monomial $c^{h+1}d^2$. The derivative of $U$ is positive
on the positive orthant. The square average of $(N/c)^{h+1}$ is
strictly positive for even exponent. For odd exponent it is strictly
negative, since $(r,s)\mapsto(1-r,1-s)$ pairs values on either
side of the strictly negative center. The triangle $m_2<m_1$
therefore gives a nonzero result for every $h$, as does the split
square for even $h$.

For odd $h$ on the split square mark the transverse current on the
original entering lead,
$$
 Y_{2,x}=\frac{N-Z\partial_{T_2}U}{U}.
$$
It is independent of $d$. The first term still integrates to zero
in the arm tails, while the second increases the difference exponent
to $h+3$ and has a strictly negative multiplier after removing
$m_1-m_2$. This proves nonvanishing for that first current.
The replay checks the 24 indicated coefficients through ten loops.

## Additional bare coefficient for placement 4

On this placement the split bare polynomial also survives for odd
$h$. Inspect the coefficient of $c^{h+2}d^0$. Both summands of the core formula enter. Put $M=N/c$. On extracting
the common factor $zM^h/Z^{h+1}$, the two terms are
$$
 \frac{[c^2d^0]a}{z}
 \quad\text{and}\quad
 2h\,\frac{b}{c^3 z^2 T_2 M}
 =2h\,s(1-r)T_3 U T_1^2 T_5^2 T_2^3 .
$$
The second equality is checked by direct factorization. In the
first term the numerator has precisely one power of $z$ and is affine in the
longitudinal offset $y$. After extracting that $z$, the remaining
tail factor is $(m_1-m_2)^{h+1}$, symmetric under simultaneous
reflection of the two tails. Reflect the leads as well by exchanging
the near and far fractions at every layer. This sends $y$ to $1-y$
and preserves the measure. Thus $y=1/2$ suffices in the affine factor.

The normalized polynomial $2[c^2d^0]a/z$ there is positive on the
ordinary square. To verify, expand it in the product of the two
degree-two Bernstein bases $\binom2i r^i(1-r)^{2-i}$ and
$\binom2j s^j(1-s)^{2-j}$. Each power $r^m s^n$ contributes at
$i,j$ with factor
$\binom im\binom jn/(\binom2m\binom2n)$. The nine coefficients
multiplied by four have respectively $22,42,16,39,70,44,39,61,35$
positive time monomials and no negative ones. The replay verifies
these counts and the degree support. Finally $N/c$ is strictly
negative in the open square, a strictly negative multiple of $r$
plus a strictly negative multiple of $1-s$. This proves the claim.
