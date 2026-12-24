# Actual active symmetry: raw five-cap conditioning and split detection costs

Scope: fixed active equal-leg near-right K5 triangle with strictly positive common cutoff c>0, then h→0 at that fixed reference. This is separate from c=0 onset, a single exclusive branch, and remote shapes. Raw offset H and nonzero gain are unknown. Use quotient q=e², analytic mean cutoff c, gamma, and a local raw amplitude A. On the equal-leg line A=2G c² G_u(c) where G is the gain and G_u is the positive radial factor of one branch. Extend A to nearby q by the paired even sum G Σ c_j² G_j(c_j), an analytic nonsingular gain coordinate near this fixed active source.

At a<c and u=c−a↓0, the five raw derivative columns in order (H,q,c,A,gamma) have leading terms
    1,
    (3/4) A k² u^(1/2),
    A u^(3/2),
    (2/5) u^(5/2),
    −(2/7) A K_gamma u^(7/2).
Here k=∂e c_+ at equal legs (nonzero), K_gamma is the common terminal log derivative's opening derivative holding common cutoff fixed (nonzero by the previously directed onset guard and continuity), and all derivatives hold the other ordered coordinates fixed. Explanation: on the symmetry wall both branches combine into A∫₀ᵘ t^(3/2)(1-t/c)² exp[-K1 t+O(t²)]dt. The q derivative arises from the paired motion u±ke of endpoints to second Taylor order: A(2/5) times (5/2)(3/2)k²/2=3A k²/4. Terms involving derivative of amplitudes or higher endpoint displacement begin at powers ≥3/2. The c derivative is the leading moving-limit factor; gamma at fixed c,A first enters through K1 t. Thus no lower-edge unknown amplitude hides the leading q signal.

Choose a_i=c−h(i/5)^2, i=1,...,5, held fixed in differentiation. Sufficiently small h at this fixed source gives an explicit invertible analytic quotient readout even with gain/offset. After column powers of h are stripped, the pure power basis at these square-root nodes has exponents (0,1,3,5,7) and exact determinant 2032128/6103515625. Hence scaled matrix and inverse tend to nonzero finite matrices; singular orders in unscaled coordinates at fixed source are 1,h^(1/2),h^(3/2),h^(5/2),h^(7/2). Parameter-specific inverse row norms give linear q noise amplification Θ(1/(|A| k² sqrt(h))) and opening amplification Θ(1/(|A| |K_gamma| h^(7/2))). The actual finite-sample IFT applies on a local chart where caps stay below both split endpoints; in practice the expected split should be small relative to the first cap's distance h/25. No uniform nonlinear noise guarantee or numeric radius is inferred. The expansion does not extend uniformly to h comparable to c without retaining the exact geometry factors.

## Edge-sliver detection versus sensing the paired shape

At fixed mean c, gamma and nonzero raw amplitude, a small split produces an upper cutoff c+k|e|+O(|e|³) (choose k>0 as magnitude). At a=c+(k/2)|e| only the upper branch contributes, with magnitude Θ(|A| |e|^(5/2)); at a=c+2k|e| both are inactive. Thus across those two caps the constant offset cancels, and an actual edge-sliver detection criterion has noise exponent |e| of order (eta/|A|)^(2/5), with constants depending on the fixed shape. Conversely across any local window of width O(k|e|) around c, raw differences for matched offset/amplitude are bounded by O(|A||e|^(5/2)); a two-hypothesis midpoint prevents uniformly better detection if one confines data to that sliver. This comparison supposes the mean edge location is available to position the sliver; it does not furnish a blind edge-finding procedure.

Using fixed deeper subedge caps senses the much larger even perturbation q. At fixed small h and admissible e with k|e|≪h, the local resolution is instead |e| of order sqrt(eta/(|A| k² sqrt(h))) near the symmetric source, using the q inverse. For a matching lower bound on a window [c−h,c+h], vary only q with c,gamma,A,H fixed. Uniformly in the window, two even-branch derivatives and x_+^(5/2) imply raw scan variation O(|A| k² sqrt(h) e²) for k|e| within a sufficiently small fraction of h (other terms have higher h powers at fixed c). This yields the same sqrt exponent via midpoint ambiguity. The two rates refer to different observation windows and should not be conflated. Both depend on active nonzero c and A; at the critical onset positive mass disappears and the inactive-side degeneracy is structural, not just worse conditioning.

Exact rational leading-matrix guard, independent exact replay passed:

Run `python 91-check-active-symmetry-five-levels.py` for the exact leading design determinant.
