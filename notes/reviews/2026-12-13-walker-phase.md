# Coupling and phase test of the eleven-dimensional cancellation

I checked the [bosonic calibration](../../explore/sugra-11d-qme/curvature-coupling/walker/calibration.md) against the two actions and the scalar bracket used in the graph computation. With the stated common normalization, the needed third-order pairing is **$+3\,483\,648$** in the oscillatory convention. This is a conditional test of the interacting tree transfer.

## Sign from varying the physical potential

Use the physical action in [Haupt, Lukas and Stelle, (2.2) and (2.9)–(2.12)](https://arxiv.org/pdf/0810.2685#page=7). Write $C$ for their three-form $A$ and $G=dC$. Suppress the overall factor $1/(2\kappa_{11}^2)$. The variations of the topological terms, modulo a boundary, give
$$
 \delta S_{\mathrm{top}}=
 \int\delta C\wedge\left[-\frac12G\wedge G-(2\pi)^4\beta X_8\right].
$$
In the cubic term all three potential variations agree. Indeed $\int C\wedge d\delta C\wedge G=\int G\wedge\delta C\wedge G$ by the degree of $C$. This reproduces both signs in (2.12) and recovers $-1/6$ in the cubic action.

On the [metric test](2026-12-13-walker.md) the two nontrivial diagonal curvature blocks give twice the trace of each even power. Contracting with the marked potential keeps just the traceless mixed curvature $B$. Hence
$$
 -(2\pi)^4 X_8
 =\frac{(\operatorname{tr}B^2)^2-2\operatorname{tr}B^4}{192}
 =\frac{e_4(B)}{24}
$$
in that product. Newton's identity gives the last factor without a choice of characteristic-class sign. Each of four marked rank-one waves must occur once in the elementary symmetric polynomial. Its coefficient is the determinant of the four pairings, with no extra $4!$. The sign from the four metric identifications $X^i=-h^{ij}dy_j$ is positive. In the ordered top form $dz^1\cdots dz^5\,dy_1\cdots dy_5\,dt$, collecting holomorphic factors takes $8+6$ transpositions for these blocks. The unit conserving test therefore gives $+\beta/24$.

## Cubic on the physical components and in the scalar bracket

The [twisted action and field dictionary, (19) and (23)](https://arxiv.org/pdf/2111.03049#page=12) allow the two physical pieces $\gamma^{2;0},\gamma^{1;1}$. A nonzero cubic using only these must contain two of the former and one of the latter. The two derivatives must be holomorphic to fill the five holomorphic positions. Each antiholomorphic and real block has degree two, so its passage through the holomorphic factors has positive sign.

For a direct conserving check let the ordered potential covectors be $c_1,c_2,c_3$ and their momenta $p_1+p_2+p_3=0$. The holomorphic determinant is
$$
 \det(c_1,p_2,c_2,p_3,c_3).
$$
Swapping the last two fields moves two blocks of degree two and preserves the sign. Swapping the first two fields replaces $p_2$ by $p_1$ and exchanges $c_1,c_2$. The $-p_3$ part vanishes, and the $-p_2$ sign cancels the exchange. These transpositions generate all six orderings. For $c_1=e^1,c_2=e^3,c_3=e^5$, $p_2=e^2,p_3=e^4$ the determinant is one. Complementary blocks $dy_1\,dt$, $dy_2\,dy_3$, $dy_4\,dy_5$ contribute another positive sign. This checks the factor six against the actual nonzero polarizations. I also replayed [the 64,800 signed tests](../../explore/sugra-11d-qme/curvature-coupling/walker/calibration.py) against the stored receipt.

Use the [ordered scalar vertex](../../explore/sugra-11d-qme/VERIFY.md#b1--explicit-form-of-the-gmu9gamma-sector) with $\varepsilon^{12345}=1$. In the scalar bracket $Q\mu^a=\delta_L I/\delta\gamma_a$. The term
$$
 \frac g6\varepsilon^{ijklm}\gamma_i\partial_j\gamma_k\partial_l\gamma_m
$$
therefore contributes $+(g/2)\varepsilon^{ajklm}\partial_j\gamma_k\partial_l\gamma_m$. For the two differentiated waves in the example this is $+g$ on component $a=1$ after polarization. There is no extra sign or factor two between the action parameter and the [strict bracket](../../explore/sugra-11d-qme/collaboration/cohomology_11d.md#1-strict-model-of-the-tree-differential-drv-chk-pending-t1-of-cohomologyreporttxt). The [unrooted integrated pairing](../../explore/sugra-11d-qme/collaboration/current_complex/README.md#nonzero-integrated-order-g-obstruction-on-the-three-plus-six-cycle) uses this normalization. The separate rooted quantity there contains an extra factor twelve.

## Comparing the exponents

Assume the tree transfer preserves both tested coefficients, takes $C=a\gamma$ on both components with one nonzero $a$, and uses the same metric normalization, orientation and top-form integral as above. Comparing $\exp(\sigma S_{11})$ to the [source convention $\exp(I/\hbar)$](../../explore/sugra-11d-qme/collaboration/current_complex/README.md) gives
$$
 \frac g\hbar=-\frac{\sigma a^3}{2\kappa_{11}^2},\qquad
 \frac{\lambda}{\hbar}=\frac{\sigma a\beta}{48\kappa_{11}^2}.
$$
The parameter in (2.9) obeys $\beta^3=(2\pi)^{-6}(\kappa_{11}^2/(2\pi^2))^2=\kappa_{11}^4/(256\pi^{10})$. Therefore
$$
 \frac{\lambda^3}{g\hbar^2}
 =-\frac{\sigma^2\beta^3}{4\kappa_{11}^4\,24^3}
 =-\frac{\sigma^2}{1024\cdot24^3\pi^{10}}.
$$
In particular for $\sigma=\mathrm i$,
$$
 -\frac{63g\hbar^2}{256\pi^{10}}+3\,483\,648\,\lambda^3
 =\frac{g\hbar^2}{\pi^{10}}
 \left(-\frac{63}{256}+\frac{3\,483\,648}{1024\cdot24^3}\right)=0 .
$$
This agrees numerically and in sign with the first cycle in the [third-order receipt](../../explore/sugra-11d-qme/curvature-coupling/third-order/result.json). The present check concerns the coefficient required there. The separate rank and bracket computations are needed for the value of that cycle. For $\sigma=1$ or $-1$ with the same real action coefficients the required third-order value changes sign. Analytic continuation of an action must track the continuation of the fields and top forms as well.

## Remaining assumptions

The common factors here refer to equality of the integrals of top forms. For instance for $z=x+\mathrm i y$ the ordered five complex pairs contribute $(-2\mathrm i)^5$ relative to the interleaved real coordinate volume. This factor occurs on both sides when both sides integrate the same forms. It must not be reintroduced on only one side. The scalar pairing, heat kernel and orientation of descent must be those used for the displayed two-loop coefficient.

More generally allow an extra multiplier $f$ in converting the physical integrals to the fixed source volume, nonzero scales $a_t,a_0$ for the physical three-form components with and without $dt$, and an extra factor $b$ in each linear metric input. With the source scalar bracket held fixed, the ratio is then multiplied by
$$
 f^2 b^{12}\left(\frac{a_t}{a_0}\right)^2
$$
because the cubic uses $a_ta_0^2$ and the curvature response uses $a_tb^4$. A common reversal of orientation or of the potential sign cancels. A different complex volume normalization or a different relative potential normalization need not cancel. The bosonic tests by themselves do not establish that these conversions are the correct ones for the full interacting twist, or exclude [terms involving antifields](2026-12-13-walker.md#what-the-bosonic-comparison-fixes) from changing the transfer. The identity checks the calibrated pair of contributions on the measured cycle, with the two parameters related as above.
