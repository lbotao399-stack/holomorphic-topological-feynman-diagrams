# Plane boundary for every binary word of weight at most eight

[boundary_words.py](boundary_words.py) computes the finite part of

\[
 \int_{\mathbb C}\frac{d^2z}{\pi}\,
 \partial_z\!\left[z^i(z-1)^j b^k(b-1)^l
 (z-b)^{-r}P_{\mathrm{word}}(z)\right],\qquad b=\bar z .
\]

Use the [same strip and circular cuts](../three-stars/boundary.md) as
the triangle boundary. First take the strip constant at fixed radii,
then the constant in the common circular parameter. Each word is real
analytic away from \(0,1,\infty\). The odd Laurent parity of the two
horizontal integrals and the semicircle cancellation therefore apply
unchanged. The answer is \(c_\infty-c_0-c_1\) for counterclockwise
circles. The function named boundary returns the multiple-zeta-value
dictionary of [mzv.py](../graphical/mzv.py). The function named parts
returns the three circle dictionaries in the order zero, one, infinity.

For a local variable \(x\) with \(y=\bar x\) write the rational factors
as \(x^a (1-x)^e y^c(1-y)^f (x-y)^{-r}\). The sign includes the
conjugate differential and orientation. The word argument in the final
column is handled by [the single-valued substitutions](../graphical/sv.py).

| Circle | \(a,e,c,f\) | Sign | Word argument |
| --- | --- | --- | --- |
| Zero | \(i,j,k,l\) | \((-1)^{j+l}\) | \(x\) |
| One | \(j,i,l,k\) | \((-1)^{1+j+l+r}\) | \(1-x\) |
| Infinity | \(r-i-j,j,r-k-l-2,l\) | \((-1)^r\) | \(1/x\) |

The extra powers \(u,v\) in the analytic factors must satisfy
\(u+v=r-1-a-c\). For each such pair use the averaged angular residue
with first exponent \(a+u\). For \(r<0\) the diagonal power is a
polynomial, so expand it by the binomial formula. The same radial
condition still applies.

## Cached word coefficients

After the chart substitution, the Brown tensor writes each word as a
finite sum of \(L_s(y)L_v(x)\) with constant multiple-zeta coefficients.
All logarithms in the final Laurent expansion occur through
\(\log(xy)\). Its constant is therefore the coefficient with both
individual log powers zero. To compute this coefficient let \(C(v)\)
be the part of the local series of \(L_v(x)\) with log power zero.
If \(v\) begins with \(k>0\) zeros, shuffle one zero into the word
obtained by removing the first zero. The left side of the shuffle
product has zero constant log power. Exactly \(k\) insertions recover
\(v\), so \(C(v)\) equals \(-1/k\) times the sum over the remaining
insertions. Each of them has fewer leading zeros. The resulting tensor
has many fewer nonzero terms. The implementation caches this contraction,
the [univariate coefficients](../graphical/expand.py) by blocks of
degree, the binomial factors and the angular moments.

The helper named coefficients returns string labels for the boundary
of \(F^n X^p Y^q\) times zero, one or two factors from \(G,K,g,k\),
where \(X=P_0,\ Y=P_1\).
With \(S_m=-P_{10^{m-1}}\) the shuffle identities are

\[
 \begin{aligned}
 F&=2S_2+XY=P_{01}-P_{10},\\
 G&=2S_3-XS_2=P_{010},\\
 K&=6S_4-3XS_3+X^2S_2/2=P_{0100}-P_{0010}.
 \end{aligned}
\]

The lower-case factors are the reflections \(g(z)=G(1-z)\) and
\(k(z)=K(1-z)\). The substitution gives
\(g=P_{101}+4\zeta(3)\) and
\(k=P_{1011}-P_{1101}+6\zeta(3)P_1\).
The shared function called word_product returns the full shuffle sum
as triples of binary word, zeta monomial and rational coefficient,
including the lower-weight terms from reflection.

The [test](check_boundary_words.py) uses full log-Laurent expansions
with explicit residues at zero and both real-axis poles, thereby
bypassing the leading-zero elimination and the cached angular weights.
It checks every binary word through weight six, the independent rational
triangle boundary, the original three shuffle expressions and rational
identities including polynomial diagonal factors. The [weight-six receipt](boundary_words.json) and [full receipt](boundary_words_extended.json)
are reproduced from this directory with

~~~sh
SV_WMAX=7 python -B check_boundary_words.py | diff - boundary_words.json
SV_WMAX=9 python -B check_boundary_words.py --extended | diff - boundary_words_extended.json
~~~
