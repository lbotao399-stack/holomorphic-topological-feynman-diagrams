# First charged character when the common level exceeds the rank

Continue the [equal positive level calculation](magnetic.md)
with $T_1=1$, $T_2=-1$. Write $\chi_j(A)$ for the character
of $\operatorname{Sym}^j\mathbf2_A$ with fundamental trace
$A$, and likewise for $B$. The first coefficient is

$$
\begin{array}{c|c|l}
 \text{range}&\Delta+J_3&\text{character}\\ \hline
 N\ge g & N+3g/2+2 &\chi_N(A)\chi_{N-g}(B)\\
 N=1<g &5g/2+2&\chi_g(A)\\
 2\le N<g &5g/2+2&
 \chi_N(A)\chi_{g-N}(A)+
 \mathbf1_{\{N\ge3\}}\chi_{N-3}(A)\chi_{g-N-1}(A)
\end{array}
$$

The final summand is omitted at $N=2$. Reversing the charges
exchanges $A,B$.

## 1. Saturating the absolute flux gaps

The combined sign cost plus the extra gap in
[§2](magnetic.md) is $g$ times the sum of squares of all
fluxes. It is at least $2g$. At least $g$ matter letters
are necessary, and $\epsilon_0\ge2$. Hence

$$
 \Delta+J_3\ge 2+5g/2.
$$

Equality forces one flux $+1$ and one flux $-1$ at the first
and second node respectively. All transfers go down in flux.
Exactly $g$ forward scalars are used with no fermions or
derivatives in the matter factor. Put $n=N-1$, the common
zero-block rank. The allowed scalar transfers have multiplicities

$$
 \begin{array}{c|cc}
 &-1&0\ \text{at node two}\\ \hline
 +1&a&b\\
 0\ \text{at node one}&e&t
 \end{array},
 \qquad a+b+e+t=g .
$$

The required exterior vector powers are $e+t$ from the
positive colour to the first zero block, and $b+t$ from the
second zero block to the negative colour. These must be at
most $n$. At each zero block its scalars alternate in colour.
This leaves $\operatorname{Sym}^t\mathbf2_A$ on the doubly
alternated entries, and exterior powers of degrees $b,e$ on
the singly alternated ones. The direct entries give
$\operatorname{Sym}^a\mathbf2_A$. Each occurs once by the
restriction of the sign representation. The sign from the
vectors is $(-1)^{b+e}$.

## 2. Summation

Use $z$ to count forward scalars. The exterior polynomial
of the doublet is $P(z)=1-Az+z^2$. Its reciprocal generates
the $\chi_j(A)$. For fixed $t$, each of $b,e$ contributes
one copy of the truncation $P_{\le n-t}$ through degree $n-t$.
The coefficient at $2+5g/2$ is therefore

$$
 [z^g]\frac1{P(z)}
 \sum_{\substack{0\le t\le n\\\mathrm{zero\text{-}block\ arrows}}}
 z^t\chi_t(A)P_{\le n-t}(z)^2 .
$$

For $n=0$ only the direct scalar array remains. For $n\ge1$
the numerator is

$$
 \begin{aligned}
 &P^2
 \sum_{\substack{0\le t\le n-2\\\mathrm{zero\text{-}block\ arrows}}}
 z^t\chi_t(A)
 +z^{n-1}\chi_{n-1}(A)(1-Az)^2+z^n\chi_n(A)\\
 &=P+z^{n+1}\chi_{n+1}(A)
 +z^{n+2}\chi_{n-2}(A).
 \end{aligned}
$$

Use $\chi_{-1}=0$ and
$\chi_{j+1}=A\chi_j-\chi_{j-1}$.
The first sum after multiplying by one factor $P$ is
$1-z^{n-1}\chi_{n-1}+z^n\chi_{n-2}$, including the empty
case $n=1$. Division gives exactly the stated answer for
$N\le g$, and zero at the absolute bound for $N>g$.

For $N=3,g=4$ the answer is $\chi_3(A)\chi_1(A)+1$, of
dimension nine. The singlet comes from the truncations on
both exterior powers. For $N=4,g=1$ the absolute bound gives
zero and the [two missing columns](magnetic.md) give dimension
twenty at exponent $15/2$.

[The replay](positive.py) sums the saturated configurations
and separately evaluates the full localized determinants using
[the two-node integrator](unequal.py). It keeps both signs of
every broken root, the independent flavour traces, fermions
and higher harmonics. The sum-of-squares bound gives a finite
flux cutoff before integration. Run
`python subject/physics/abjm/positive.py`. See [output](positive.log).
