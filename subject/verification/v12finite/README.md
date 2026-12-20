# Relative pure BF cohomology at finite rank

Independent AI review of [Budzik et al., arXiv:2306.01039v2](https://arxiv.org/pdf/2306.01039v2), printed pp. 51–54, 60–61. The MAP uses earlier equation numbers. The PDF SHA-256 is `882af2c113abe0af4894e807ab00f5641bf16a68063330121c82c47d6d316604`.

| MAP | Calculation |
|---|---|
| 36 | Reproduced (8.1)–(8.5) as vanishing of higher spectral-sequence differentials. |
| 39 | Reproduced the characters (8.8)–(8.10). The literal $SU(2)$ entry at $M_R=12$ in Table 3 fails the cycle test. Two stable products have the wrong weight. |
| 38 | Tree diagnostic only. Table 2 agrees through $M_R=6$ with $x$ absorbing $pq$ for each $b$. The comparison of dimensions does not establish surjectivity in (8.7). |

## Reproduction

Run from this directory with C++20, GMP including its C++ headers, and Python 3.9 or later. The first command checks the stored [ranks](ranks.txt) by a separate character expansion. The second recompiles, regenerates all ranks serially, runs the direct trace tests and compares both files byte for byte against the ranks and [log](checks.log). Set `GMP_PREFIX` to the installation prefix when needed.

~~~sh
python3 -B review.py
sh run.sh
~~~

Each line of the rank file gives

~~~text
N n1 n2 b-count ghost-degree chain-dimension rank-Q0 tree-dimension rank-d1 one-loop-dimension witness
~~~

Both ranks are outgoing. Only nonempty chain spaces with $n_1\le n_2$ occur. Exchange of the two directions preserves the ranks. The witness column is 1 for a surviving Table 3 expression, 0 for no printed test, $-1$ for a failed cycle test and $-2$ for a boundary.

## Relative complex

Use the constant-gauge invariants of (3.5). The commuting jets $\partial_1^j\partial_2^k b$ carry weights $(j+1,k+1)$, and the odd jets $\partial_1^j\partial_2^k c$ carry $(j,k)$ with $j+k>0$. In (8.2) the $b$-count is $|b|$, the ghost degree $i=C_R$ counts $c$ jets, and $M_R=n_1+n_2$.

[exact.hpp](exact.hpp) uses matrix units $E_{ij}$ off the diagonal and $E_{ii}-E_{i+1,i+1}$ on it for the complexified traceless algebra. For each list of jet multiplicities, take the common kernel of the simple raising operators on the zero-weight space. Complete reducibility identifies this kernel with the invariants. Symmetric and exterior monomials implement all trace identities at the chosen rank.

Independently, [review.py](review.py) multiplies one geometric series per even colour component and one two-term factor per odd component. In simple-root coordinates, the adjoint weights are $0,\pm1$ for $SU(2)$ and $0,0,\pm(1,0),\pm(0,1),\pm(1,1)$ for $SU(3)$. If $m$ denotes the resulting weight multiplicity in a fixed block, the Weyl numerator extracts respectively

$$
m_0-m_1,\qquad m_{00}-m_{10}-m_{01}+m_{21}+m_{12}-m_{22}.
$$

The same test is applied separately to each list of jet multiplicities. The 1,276 recorded blocks reproduce all nonzero invariant dimensions. The total dimensions including reflected blocks and the vacuum are

| $N$ | $M_R$ bound | All colour monomials | Invariants | $\operatorname{rank}Q_0$ | $\dim H(Q_0)$ | $\operatorname{rank}d_1$ | $\dim H(d_1)$ |
|---|---|---|---|---|---|---|---|
| 2 | 14 | 17,815,292 | 479,124 | 236,200 | 6,724 | 3,358 | 8 |
| 3 | 8 | 5,194,135 | 8,250 | 3,964 | 322 | 158 | 6 |

[bf.hpp](bf.hpp) prolongs $Q_0b=[c,b]$, $Q_0c=[c,c]/2$ by the binomial rule. The undifferentiated ghost multiplies the total gauge action, which vanishes here. The differential $d_1$ is induced by the translation-covariant one-loop triangle of [the fan calculation](../../../sources/LLC_main.tex), lines 2323–2343, in the normalization of (C.3–4). The [graph identity](../../foundations/text/sections/s09_quantization.tex) and [pure BF master equation](../v12planar/bootstrap.md) supply nilpotence.

Specifically, for an input $b^A$ followed by $c^B$ or $b^B$, use the structure constants $f^A{}_{DE}$ of the displayed matrix basis. With $g^{EF}$ the inverse of $-2\mathrm{Tr}(t_Et_F)$, the respective outputs before distributing the input derivatives are

$$
\begin{aligned}
&f^A{}_{DE}g^{EF}f^B{}_{CF}\,
   \partial_\alpha c^C\partial^\alpha c^D,\\
&f^A{}_{DE}g^{EF}f^B{}_{CF}
   \left(\partial_\alpha c^C\partial^\alpha b^D-
         \partial_\alpha b^C\partial^\alpha c^D\right).
\end{aligned}
$$

The spinor contraction is written in determinant order $1,2$ minus $2,1$. A pair of $c$ jets gives zero. Use the pair sign in (C.2). For input derivative multi-indices $n,m$, let $\partial_{(C)},\partial_{(D)}$ differentiate only the indicated output factors. The second spoke weights $u,v$ on the triangle give

$$
2\int_0^1 du\int_0^u dv\,
 \left((1-u)\partial_{(C)}+(1-v)\partial_{(D)}\right)^n
 \left(u\partial_{(C)}+v\partial_{(D)}\right)^m .
$$

The factor 2 cancels the area $1/2$. When $n=0$, moving $k,l$ of the two derivative types from the second input to the $D$ factor gives the coefficient

$$
\binom{m_1}{k}\binom{m_2}{l}
\frac{2}{(m_1+m_2+2)(k+l+1)}.
$$

For general $n$ the first and second weights on each factor add to one. Equivalently one can move the first derivatives to the total derivative minus the second input derivative. The integral is evaluated with exact rational beta integrals.

[finite.cpp](finite.cpp) computes a kernel on a coordinate complement of the incoming $Q_0$ image. It applies $Q_1$ to these representatives, reduces the results modulo $Q_0$ boundaries and reconstructs every reduced column in the target tree kernel. It verifies $d_1^2=0$ throughout. At $(|b|,i)$ each page dimension is the preceding dimension minus the incoming and outgoing ranks. The incoming sources are $(|b|,i-1)$ for $Q_0$ and $(|b|+1,i-1)$ for $d_1$. All elimination is over the rationals.

## Rows 36 and 39

Each nonzero one-loop block is one-dimensional and has $n_1=n_2$. The triples give $(n_1,|b|,i)$.

$$
\begin{aligned}
SU(2)\quad &(0,0,0),(1,0,2),(3,2,2),(5,4,2),(5,1,5),\\
           &(6,2,4),(7,6,2),(7,3,5),\\
SU(3)\quad &(0,0,0),(1,0,2),(2,1,2),(2,0,4),(4,3,2),(4,2,4).
\end{aligned}
$$

Each term in an order-$r$ obstruction contains loop orders adding to $r$ and one fewer tree homotopy than differentials. By (3.44–45) it preserves $(n_1,n_2)$ and sends

$$
(|b|,i)\longmapsto (|b|-r,i+1).
$$

There is no such pair on this page for $r\ge2$. Since $0\le |b|\le\min(n_1,n_2)$ the filtration is finite. This proves collapse and the graded dimensions in the indicated ranges. It makes no assertion that the bare $Q_r$ vanish on chains.

The signed weight is $(-1)^i p^{n_1}q^{n_2}u^i$. The two truncations are

$$
\begin{aligned}
\left.\chi_1^{SU(2)}\right|_{M_R\le14}
&=1+pqu^2+p^3q^3u^2+p^5q^5(u^2-u^5)+p^6q^6u^4
  +p^7q^7(u^2-u^5),\\
\left.\chi_1^{SU(3)}\right|_{M_R\le8}
&=1+pqu^2+p^2q^2(u^2+u^4)+p^4q^4(u^2+u^4).
\end{aligned}
$$

For $SU(3)$, equation (8.9) prints terms through $M_R=4$. The dimension is zero at 6 and two at 8. In the ordinary traces of (5.19), $C_n=\mathrm{Tr}(b^n\partial_\alpha c\,\partial^\alpha c)$. The direct tests give $C_3,C_1^2$ at 8 and $[C_2C_0]=-2[C_1^2]$.

At stable rank take the [single-trace computation](../v12planar/README.md) and the trace scaling of §5.2. Splitting is suppressed and merging lowers trace count. Filter by the number of traces. On the associated graded, $d_1$ acts on individual factors. At fixed weight the filtration is finite, and taking symmetric powers in characteristic zero leaves the polynomial algebra on the even $C_n$ on the next page. No odd target remains. Thus the graded character is

$$
\chi_1^\infty=\prod_{n=1}^{\infty}\frac{1}{1-p^nq^nu^2}.
$$

The stable Table 3 entries $C_0^3$ at 8 and $C_1C_0^3$ at 12 have actual weights 6 and 10. The missing products are $C_0^4$ and $C_1C_0^4$, respectively.

## The $SU(2)$ representative at $M_R=12$

[letters.hpp](letters.hpp) expands each printed finite-rank trace in components. [witness.cpp](witness.cpp) applies $Q_1$ to the original polynomial before changing the tree representative. In (5.19), $A_2=\mathrm{Tr}(b^2)$ and $B_{1,2}=\mathrm{Tr}(b\partial_2 c)$. Every explicit finite-rank entry in Table 3 passes except the following one at $M_R=12$.

$$
B_{1,2}(\partial_1\partial_2B_{1,2})(\partial_1^2 C_0).
$$

There is a direct obstruction without matrix reduction. Restrict the output to the Cartan generator $H=E_{11}-E_{22}$. All tree boundaries vanish there since all brackets vanish. For this restriction only, write $b_{jk},c_{jk}$ for the coefficients of $H$ in the jets with $j,k$ derivatives. Thus

$$
B_{1,2}=2b_{00}c_{01},\qquad C_0=4c_{10}c_{01}.
$$

After restriction the colour chain $f^A{}_{HE}g^{EF}f^B{}_{HF}$ vanishes unless the inputs are opposite roots. In either root order $2(-1/2)(-2)=2$. Every trace has length two. A contraction across traces leaves a trace with one root and one $H$, which vanishes. Within $B_{1,2}$ the two root orders contribute equally and the derivative weights of the second spoke are $2/3,1/3$. The two differentiated ghost terms coincide by odd interchange and the determinant sign. Therefore

$$
\left.Q_1 B_{1,2}\right|_H
=4\left(c_{11}c_{01}+c_{10}c_{02}\right)
=\left.\partial_2 C_0\right|_H.
$$

The whole variation restricts to

$$
\left.
\left((\partial_2 C_0)(\partial_1\partial_2B_{1,2})
-B_{1,2}(\partial_1\partial_2^2 C_0)\right)\partial_1^2 C_0
\right|_H.
$$

The term with undifferentiated $b$ cannot contribute to the ordered monomial $b_{01}c_{01}c_{10}c_{02}c_{11}c_{30}$. Its only source in the other term is

$$
(4c_{10}c_{02})(2b_{01}c_{11})(4c_{30}c_{01})
=32 b_{01}c_{01}c_{10}c_{02}c_{11}c_{30}.
$$

Thus the printed product fails the $d_1$ cycle test.

At $(6,6,2,4)$ in the order $(n_1,n_2,|b|,i)$ the ranks are

$$
\begin{aligned}
\dim H(Q_0)&=730-230-478=22,\\
\dim H(d_1)&=22-9-12=1.
\end{aligned}
$$

All the candidates below are tree cycles. The source rank starts with tree boundaries and one-loop images of incoming tree classes, $478+12=490$. Append the candidate. The target rank starts with tree boundaries at $(6,6,1,5)$. Append its $Q_1$ variation.

| Expression | Source rank | Target rank |
|---|---|---|
| Printed | $490\to491$ | $737\to738$ |
| Spin-zero projection of printed | $490\to491$ | $737\to738$ |
| Combination below | $490\to491$ | $737\to737$ |

For this projection $E$ replaces one direction-2 derivative by direction 1 and $F$ does the reverse, counting the choices. The weight-zero subspace of eight derivatives has integer spins at most four. Since $FE$ acts there by $j(j+1)$ at spin $j$, the projector is $\prod_{j=1}^4(1-FE/(j(j+1)))$. The same Cartan coefficient after spin projection is $16/3$. The exact surviving combination, with coefficient 2 fixed by the first nonzero residual and then checked in all coordinates, is

$$
A_2(\partial_1\partial_2 C_0)^2
+2(\partial_1\partial_2 A_2)C_0(\partial_1\partial_2 C_0).
$$

[appendix.hpp](appendix.hpp) also evaluates the literal (C.6–7) with the parameters $C_1=-2,C_2=0$ of (C.5). These constants are unrelated to the traces of (5.19). The printed rule puts every first-input derivative on the $D$ factor. On the part with no differentiated $b$, the result differs from the determinant convention above by a common factor $-2$, checked before taking a quotient. On the full printed polynomial the two orders of the $bb$ input give **linearly independent** nonzero $Q_0Q_1$ images. The spin-zero projection gives the same rank two. Neither a nonzero rescaling nor an average of the two orders restores tree closure. The translation-covariant triangle gives $Q_0Q_1=0$ but a nonzero target tree class. This tests the printed formulas and the graph kernel. It does not identify the authors' unpublished implementation.
