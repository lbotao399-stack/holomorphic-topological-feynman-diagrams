# The eleven-dimensional eight-flux vertex and parallel spinors

Take the bosonic action proposed by [Bobev and Gautason, (2.1)–(2.7), (G.20)](https://arxiv.org/abs/2612.29286v1).
Its $-T_{\mathrm{M2}}\int A_3\wedge X_8$ fixes the same physical scale as the [curvature comparison](../walker/calibration.md).
With the common factor $1/(2\kappa_{11}^2)$ removed,
$$
 2\kappa_{11}^2 b_1 T_{\mathrm{M2}}=\frac{\pi^2\ell_p^6}{18432}.
$$
Work first on flat three-dimensional Minkowski space times eight Euclidean directions, with constant internal self-dual four-form $G_4$. Complexify bilinearly. The [Clifford contraction](../linear/symbol.md) $\Gamma(G)=G_{abcd}\Gamma^{abcd}/4!$ is restricted below to the eight positive-chirality spinors.

**On the two-derivative solutions the full order-$\ell_p^6$ scalar correction inside the common factor is**
$$
 \boxed{\displaystyle\frac{\pi^2\ell_p^6}{131072}\det\Gamma(G).}
$$
In the parallel, purely magnetic, flat ansatz the order-$\ell_p^6$ equations admit a continuation exactly when the leading background admits a nonzero constant supersymmetry parameter. The nonzero flat tests are complex. There is no nonzero real Euclidean self-dual flux of zero norm.

A [real magnetic family](ads.md) instead has negative external curvature. The 522 scalar contractions split its equal-radius central charges at fixed integer periods. The [abelian levels](levels.md) and [rotation levels](helicity.md) each determine the splitting. The [full classical scalar spectrum](mixed.md) and [higher spins](helicity.md#transverse-modes) give the same stability criterion as the four radii alone. The [M2 and M5 probe bound](probe.md) excludes compact nucleation bubbles for a membrane or a five-brane with vanishing worldvolume three-form.

On [two K3 surfaces](k3.md) the mixed term measures the determinant on the four parallel spinors. The pointwise determinant may vanish while the integrated flux response is nonzero. The [volume equation](volume.md) obstructs a continuation even on K3 times a flat four-torus with no membrane sources. For real quantized flux the thirteen saturated pairs split into [four integral level types](k3_levels.md) with [equal leading vector and scalar masses](k3_mass.md). Adding a primitive rank-one $(1,1)$ pairing gives [61 mass and level combinations at charge 24](rank_three.md). In the [equal-mass family](resonance.md) a wrapped membrane has exponentially decreasing classical mass along a flat direction at fixed integral flux.

## All 147 contractions

Self-duality gives
$$
 G_{acde}G_b{}^{cde}=\tfrac18g_{ab}G_{cdef}G^{cdef},\qquad
 G_4\wedge G_4=|G_4|^2\,\mathrm{vol}_8,\qquad |G_4|^2=G_{abcd}G^{abcd}/24.
$$
The first equality follows by varying $\int G_4\wedge *G_4$ at fixed $G_4$, since the variation of $*$ exchanges the two dualities. The two equations (2.2) reduce to $|G_4|^2=0$. All derivative, curvature and Chern–Simons terms in the correction vanish.

Before imposing this equation the result for the scalar in (G.20) is
$$
\begin{aligned}
 \mathcal L_{(0,8,0)}
 &=\frac9{64}\det\Gamma(G)\\
 &\quad+\operatorname{tr}(\Gamma(G)^2)\left[
 \frac{190383011}{983040}\operatorname{tr}(\Gamma(G)^6)
 -\frac{71068573}{786432}\operatorname{tr}(\Gamma(G)^4)\operatorname{tr}(\Gamma(G)^2)
 \right.\\[-2pt]
 &\hspace{83pt}\left.
 +\frac{3852889961}{23592960}\big(\operatorname{tr}(\Gamma(G)^3)\big)^2
 +\frac{330440097601}{13589544960}\big(\operatorname{tr}(\Gamma(G)^2)\big)^3
 \right].
\end{aligned}
$$

Indeed the Clifford map is symmetric, traceless and zero on the negative chirality space. The Clifford trace pairing gives $\operatorname{tr}(\Gamma(G)^2)=16|G_4|^2$, hence the map is an isomorphism onto traceless symmetric matrices by dimension $35$. The positive spin representation maps $\mathrm{Spin}(8)$ onto $\mathrm{SO}(8)$ since the derivative is injective and both Lie algebras have dimension 28. It suffices to compute on a real diagonal section and extend the resulting polynomial identity to complex forms.

Label the eight frame directions by three-bit strings in integer order. For a nonzero string $i$, take $A_i=\{x:x\cdot i=0\}$ with binary dot product. Give the two increasing four-frames $A_i,A_i^c$ equal component $f_i$. Both orientations have positive star sign. The seven Clifford monomials commute, square to one and are orthogonal in trace. Products of the three for $i=1,2,4$ give the others up to signs and volume. Their eight joint eigenspaces have dimension one by the traces of the seven nonidentity products. The eigenvalues for binary characters $t$ are
$$
 2\sum_{\substack{1\le i\le7\\ \text{plane pairs}}}
      (-1)^{t\cdot i}\epsilon_i f_i,\qquad
 (\epsilon_1,\ldots,\epsilon_7)=(1,1,1,1,1,-1,-1).
$$
This spans the full traceless diagonal.

For each connected contraction of $n$ tensors choose one vertex whose deletion leaves a connected graph. Fix its four labels in slot order to $0,1,2,3$. The other vertices require zero binary sum of incident labels. The spanning tree after deletion fixes all but $n-2$ labels. Enumerate these, reject repetitions at a vertex, and multiply each component by its ordering sign. Restore each of the $8\cdot7\cdot6=336$ possible ordered first vertices by an affine permutation of the binary space. Such permutations are even, as checked on translations and elementary row additions. They act by signed permutations of the seven $f_i$. Each chosen permutation gives a bijection to the corresponding fiber.

There are 138 connected contractions, six splittings $2+6$ and three $4+4$. The [replay](flux.py) verifies the entire coefficient vector of length $\binom{14}{6}=3003$ in the seven trace products of degrees $8,6+2,5+3,4+4,4+2+2,3+3+2,2+2+2+2$. In particular the terms surviving modulo the quadratic trace are
$$
 -\frac9{512}\operatorname{tr}(\Gamma(G)^8)
 +\frac3{320}\operatorname{tr}(\Gamma(G)^5)\operatorname{tr}(\Gamma(G)^3)
 +\frac9{2048}\big(\operatorname{tr}(\Gamma(G)^4)\big)^2.
$$
Newton's identity gives the determinant above. On the two null inputs the [values](flux.log) are

| $(f_1,\ldots,f_7)$ | kernel dimension | determinant | $\mathcal L_{(0,8,0)}$ |
|---|---:|---:|---:|
| $(1,\mathrm i,0,0,0,0,0)$ | 0 | 4096 | 576 |
| $(1,-1,\mathrm i,-\mathrm i,0,0,0)$ | 2 | 0 | 0 |

## Why the determinant tests the field equations

At constant flux on the flat product a term containing a single $R$ or $\nabla G_4$ has first variation a total derivative with constant coefficients. Terms with more such factors give zero. The variation of (G.20) with respect to $A_3$ also integrates by parts to zero. Consider its metric derivative at fixed form.

The traceless internal metric variation gives zero. At a diagonal spin matrix the stabilizer contains the lifts of every even sign change on positive spinors. The traceless metric representation, expressed using positive spinors as the eight-dimensional vector representation, is one of the two spaces of four-forms. This is the same Clifford isomorphism above with vector and positive spin representations exchanged by triality. No four-form is fixed by all even sign changes, since one may flip one of its four directions and one outside. Extend the result by polynomiality. There is no mixed derivative by external Lorentz invariance. Sixteen inverse metrics occur, so the derivative with respect to the inverse metric of the density, divided by $\sqrt{-g}$, is
$$
 \left(-\tfrac12 g_{\mu\nu}\,,\,\tfrac32 g_{ab}\right)\mathcal L_{(0,8,0)}
$$
on external and internal slots respectively.

Even if the constant metric and internal flux vary at this order, $G_4\wedge G_4=0$ is still required. At a leading self-dual solution its linearization forces the variation of $|G_4|^2$ to vanish, since the metric contribution vanishes at null norm. The external two-derivative Einstein tensor and flux stress therefore cannot cancel a nonzero determinant. If the determinant is zero the original fields already solve the corrected bosonic equations through this order.

For a constant spinor $\epsilon$ the two-derivative gravitino equation on the external directions gives $\Gamma(G)\epsilon=0$. Internally use
$$
 2\Gamma(\iota_a G_4)=[\Gamma_a,\Gamma(G)],\qquad
 12\,\delta\psi_a=\Gamma_a\Gamma(G)\epsilon-3\Gamma(\iota_aG_4)\epsilon.
$$
Any positive-chirality kernel vector works, since $\Gamma(G)$ vanishes on negative spinors. Conversely if the positive block is invertible the external equation leaves only negative chirality, and the internal equation forces $\Gamma(G)\Gamma_a\epsilon=0$ for every internal direction, hence $\epsilon=0$.

For the primitive $(2,2)$ locus of [Appendix D.6](https://arxiv.org/pdf/2612.29286v1#page=62) two positive spinors are killed. Indeed in the exterior algebra realization the trace contractions vanish by primitivity and the normal ordered term kills both the vacuum and the top form. Conversely these real forms exhaust the traceless symmetric matrices on the remaining six spinors by dimension $36-16=20$. Modulo the quadratic trace, degree eight on six traceless eigenvalues has only the independent products of degrees $5+3,4+4$. The restriction from eight eigenvalues thus has rank two and kernel generated by the determinant. This derives the two constraints on $G^8$ and fixes the surviving coefficient without a no-force assumption. It concerns the parallel algebraic sector. Higher-derivative fermion transformations are not required.

## Replay

[Source files at the pinned commit](https://github.com/fridrikfreyr/M-theory-eight-derivatives/tree/de978e9bd37ac195f82256b7155ab03d0863df9f/action) · [checksums](source.sha256) · [exact loader](source.py)

Use Python with NumPy and SymPy. The loader fetches the nine files in a temporary directory. To run offline, append the path of the author's `action/` directory to each Python command.

~~~sh
python3 -B flux.py | cmp - flux.log
~~~
