# Two gravitons remove the first-order obstruction

Use the [complete classical basis](spectrum.md) in the relative
$SU(2)$ complex. At length $Y=7+2n$ let $m$ be the excitation of
$O_m$ and $r=n-m$ the number of factors $(w_2)^i$. The following
table applies to every odd translation of the primary and all
flavour components. The target of $d_1=[Q_1]$ includes jets.

| Excitation | Graviton count | $d_1$ |
|---|---|---|
| $m=0$ | any | zero, with closed completions to all orders |
| $m\ge1$ | $r=0,1$ | injective on the combined subspace |
| $m\ge1$ | $r\ge2$ | zero |

In particular the length-graded **rank** is

$$
 \operatorname{rank}d_1\big|_{Y=7+2n}
 =
 \begin{cases}
 0&n=0,\\
 8&n=1,\\
 32&n\ge2 .
 \end{cases}
$$

The kernel has dimension $8\binom{n+3}{3}$ minus that rank. For
example at length 13 the kernel has 128 classes. Of these 80
dress the threshold and 48 dress the first excitation with exactly
two gravitons. The latter 48 pass the first-order test. No assertion
about their higher obstructions is used here.

## A polynomial primitive

Use the [ordered operators and normalization](README.md).
For each integer $m\ge1$ the following equality holds for an
invariant polynomial $P_m$ with one jet in each direction, containing
no undifferentiated ghost.

$$
 \widetilde Q_0 P_m
 =\big((w_2)^3\big)^2 \widetilde Q_1 L_3L_2L_1 O_m .
$$

The right side is an ordinary product with the **image**. Taking
cohomology gives the image of the product, by the first order of
[the marked Leibniz identity](../../../foundations/bv/marked/product.md).
Thus the equation above suffices. The cross terms from acting on
the input product are accounted for by the marked product correction.

Here is a coefficient specification of $P_m$. Restrict the
undifferentiated $x_{123}$ to $h$ as in the [regular orbit calculation](band.md).
Keep the two differentiated field strengths and all other jets
unrestricted. Denote the five integer polynomials encoded in
[primitive.tsv](primitive.tsv) by $p_j$, $0\le j\le4$, one column per
polynomial. The restriction is

$$
 P_m\big|_{x_{123}=h}
 =\frac{4^m}{145675530}
 \sum_{\substack{0\le j\le4\\\mathrm{binomial\ basis}}}
 \binom{m-1}{j}p_j .
$$

[The decoder and verifier](dressing.py) uses the following order.

1. Form pairs of differentiated letters, allowing the differentiated
   ghost. For species $U,V$ ordered by subset mask then colour,
   use $U_+V_--U_-V_+$, taking just $U_+U_-$ for an identical
   odd species. Use the monomial order of [the component code](../n4su2.py).
2. Fill with ordinary scalars and fermions to deficits
   $(Y'-\theta_1,Y'-\theta_2,Y'-\theta_3)=(4,4,2)$, where
   $Y'=10+2m$ is the primitive length. Impose colour weight zero
   and take the Weyl sum including the sign of the suppressed
   field-strength power. There are 16,560 such inputs.
3. Group by the colour and size of the subset of each remaining
   letter, retaining the distinction between differentiated and
   ordinary letters and taking the smaller of the two Weyl labels.
   In increasing block order take the row-reduced basis of the
   common kernel of the two flavour derivations replacing $1$ by
   $2$ and $2$ by $3$. Clear denominators and divide by the positive
   gcd. This gives 3,774 vectors numbered from zero. An omitted
   row in the coefficient file is zero.

These choices just compress a witness. Completeness of the primitive
ansatz is unnecessary. For each decoded $p_j$ the verifier checks
the weights, Weyl sign, flavour and spin conditions directly.
For each monomial length $l$ on the restriction, the suppressed
power at the first contributing excitation $m=j+1$ is
$k=10+2(j+1)-l$. It is nonnegative. The corresponding part is
killed by $D_E^{k+1}$, where $D_E$ acts on all remaining colours
including the jets. By [the orbit criterion](band.md#restriction-to-a-regular-orbit)
it extends uniquely to an invariant homogeneous polynomial in
$x_{123}$ of degree $k$. Increasing $m$ increases the power by
two at each step and preserves the criterion. In particular no
denominator in a dynamical field is needed at the origin.

## Verification at arbitrary excitation

For the restricted differential on a length-$l$ monomial, the
three derivatives in the suppressed field-strength coordinates are
$D_E/2$, multiplication by $10+2m-l$, and $-D_F/2$, respectively,
in the order $e,h,\mathrm f$. Multiply these on the left by the
corresponding variations $\widetilde Q_0 x_{123}$, and also act by
$\widetilde Q_0$ on the remaining letters. The latter operation
can create undifferentiated $x_{123}$ from a field-strength jet,
so apply the restriction again. This gives an affine operator in $m$.
In the binomial basis its action uses

$$
 m\binom{m-1}{j}
 =(j+1)\binom{m-1}{j}+(j+1)\binom{m-1}{j+1}.
$$

On the source, the square $f\cdot f$ of the primary is translation
invariant and has value four on the restriction. For each of
$O_0,f\cdot\xi,\chi$ take the triple translate, multiply it by
$(f\cdot f)^q$, apply the fan and restrict. Divide by $4^q$.
The result is a polynomial of degree at most two in $q$, since
the fan has exactly two differentiated inputs. For each of the three
terms the [verifier](dressing.py) evaluates $q=0,1,2$ and interpolates.
At $q=m,m-1,m-1$ multiply the three results by
$1,m/4,m(2m+1)/12$, respectively. Multiplication by the two
restricted gravitons gives the source divided by $4^m$. Its degree
is at most four.

The equality divided by $4^m$ therefore has six binomial coefficients
to check. The table gives the [full coefficient comparison](dressing.log)
after clearing denominators. No projection on output representations
is used.

| $j$ | Monomials in $p_j$ | Monomials in the image coefficient | Nonzero differences |
|---:|---:|---:|---:|
| 0 | 47,422 | 19,132 | 0 |
| 1 | 47,618 | 10,396 | 0 |
| 2 | 39,066 | 3,204 | 0 |
| 3 | 23,130 | 528 | 0 |
| 4 | 1,592 | 32 | 0 |
| 5 | 0 | 0 | 0 |

Both sides are invariant and have equal length and weights, so
injectivity of the restriction proves the polynomial identity.
Run `python3 dressing.py` here with `python-flint` and `sympy`.
The rational verification uses neither the prime nor the pivot
choices used to find the coefficients.

## From the last translate to every state

Write $K_i$ for the [odd lowering derivation](README.md#odd-translations-and-a-lowering-operator).
On derivative-free inputs the kernel of $d_1$ is preserved by
$K_i,L_j$ and by multiplication by a graviton. It is also preserved
by $SL(3)$ since the superfield measure and contractions are invariant.
With $E^j{}_i$ the [subset replacement](spectrum.md#the-trace-contraction),
the derivations satisfy

$$
 \{K_i,L_j\}=\delta^j_i\deg_\theta-E^j{}_i .
$$

On a letter containing $i$, removal before insertion carries
coefficient $|J|-1$, while insertion before removal carries $|J|$
when nonzero. This gives the formula with the exterior sign.
[All 63 subset tests](dressing.log) check the signs.

Fix $n$ and induct in increasing $m$ through $0\le m\le n-2$.
The threshold case is [closed to all orders](README.md#independence-and-survival).
Assume all states at lower excitation belong to the kernel. In the
quotient by their span take

$$
 V=\big((w_2)^3\big)^r O_m,\qquad r=n-m .
$$

In this quotient $K_i V=0$. Indeed a term of excitation $m'$ and
$k'$ translations in $K_i V$ would have $2m'+k'=2m-1$ by the
[classical basis](spectrum.md). The lower span is stable under
$K_i$ by commuting it through the translations using the displayed
anticommutator, then applying the same degree argument. Other
flavour components obey the same calculation.

The two-graviton primitive and multiplication give
$L_1L_2L_3 V\in\ker d_1$. The weights of $V$ are $(b,b,b+r)$ with
$b=4+2m+r$. All replacements $E^j{}_i$ with $j>i$ kill $V$.
Commuting the lowering operators in order $1,2,3$ therefore gives,
modulo lower excitations,

$$
\begin{aligned}
 K_1 L_1L_2L_3 V&=(2b+r+2)L_2L_3 V,\\
 K_2 L_2L_3 V&=(2b+r+1)L_3 V,\\
 K_3 L_3 V&=2b V .
\end{aligned}
$$

All three coefficients are positive. This proves $d_1 V=0$.
Flavour rotations span every degree-$r$ polynomial in the gravitons,
and translations recover the whole multiplet.

For $m\ge1$ with zero or one graviton, the
[diagonal test](README.md#testing-the-last-descendant) separates
the images of the triple translates. To separate arbitrary
translates at the same total weight, take the smallest number
of translated slots present and act with its complement. This
kills every larger set and every different set of the same size.
The number of slots fixes $m$ at that weight. Iterate to get
injectivity on the stated combined subspace. This accounts for
$8$ images from an excited bare core and a further $3\cdot8$
from an excited core with one graviton whenever both occur.
