# The spinor chirality test above degree six

Use the [heterotic index](README.md#what-is-counted) at zero tangent curvature, keeping a fixed frame for the gauge torus. On a block $D_r^+$, $r=8$ or $16$, reverse one Cartan coordinate $X_i$. Let the difference mean the original minus the reflected expression. The integral coset contributes zero to the difference. The two half-integral cosets enter with opposite signs. The difference of the two theta sums is therefore
$$
 \prod_{i=1}^{r}
 \left(\sum_{\substack{m\in\mathbb Z\\\mathrm{half\text{-}integral\ charges}}}
             (-1)^m q^{(m+1/2)^2/2} e^{(m+1/2)X_i}\right).
$$
Each factor has the [theta product](https://arxiv.org/pdf/2305.06196#page=71)
$$
 q^{1/8}(e^{X_i/2}-e^{-X_i/2})
           \prod_{n\ge1}(1-e^{X_i}q^n)(1-e^{-X_i}q^n)(1-q^n).
$$
Consequently every variable in the block must appear. The coefficient of $X_1\cdots X_r$ in the difference of the block theta functions is
$$
             q^{r/8}\prod_{n\ge1}(1-q^n)^{3r}
                  =\Delta^{r/8}.
$$

For a single exceptional block set the other block to zero gauge argument. Its unflavoured theta function is $E_4$ by weight four and constant one. For two exceptional blocks take the successive differences on the two blocks. After the common oscillator denominator $\Delta$, the results are

| Difference in $Z$ | Monomial | Coefficient |
|---|---|---|
| One exceptional block | $X_1\cdots X_8$ | $E_4$ |
| Both exceptional blocks, successively | $X_1\cdots X_{16}$ | $\Delta$ |
| One $D_{16}^+$ block | $X_1\cdots X_{16}$ | $\Delta$ |

In the last row the first nonzero term is at $q^1$. The $2^{15}$ minimal spinor weights have norm squared four and contribute $2^{15}/2^{16}=1/2$ before taking the difference, which doubles the result. In the first row the analogous $2^7$ weights give $1/2$ already at $q^0$. These are comparisons of labelled torus charges. The single reflection exchanges the two lattice embeddings, so the comparison does not assert a difference of unflavoured spectra.

In particular the first row detects the [octic invariant](../exceptional/fourth.md#restriction-to-sixteen-dimensional-rotations) that the reflection average discards. The third row detects the spinor coset of $\operatorname{Spin}(32)/\mathbb Z_2$ beyond the adjoint root shell. The coefficient sequence of the last two differences starts at $q^1$ with
$$
        1,-24,252,-1472,4830,-6048,-16744,84480,-113643,
                              -115920,534612,-370944 .
$$

The [level-two disk test](../exceptional/octic/index.md) gives an independent meaning to the first row. For the candidate colour $8![Z]_8$, this coefficient multiplies the primitive third-order obstruction. Subtracting the two adjoint terms leaves only products of quadratics. Their first mixed Fourier coefficient reproduces the [two ten-gauge readings](../exceptional/octic/waves.md).

The [full series of primitive coefficients](../exceptional/higher/series.md) extends the calculation to degrees twelve through thirty. In the single lattice block with all 24 oscillator towers the $q^1$ trace agrees in every positive degree with that of $3875\oplus17\cdot248$.

[Direct charge products](spin.py) and [replay](spin.log) sum the two parities separately, without using the triple product to generate the charges.
