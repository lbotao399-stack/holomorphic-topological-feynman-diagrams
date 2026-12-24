# Endpoint limits in the ratio-kernel compactness theorem are substantive

Use the actual named rank-five nonshared-terminal measurement of SIMPLE_RANK5_SHARP_TERMINAL_AND_RATIO_NO_GO.md, with the unknown profile h left at old terminal 1. Denote its finite log law by m(t)dt, known to be nonzero by its signed coarea. The existing no-go is uniform over all finite Gaussian/tent widths when their scalar weights extend with a finite endpoint limit. The following counterexample shows why one cannot replace those hypotheses simply by “bounded continuous diagnostic marker of arbitrary fixed shape, with variable width.”

Allow the experimenter to multiply the unknown physical profile at its **same** vertex by a known diagnostic shape b(|x|/L), keeping the rest of the graph unchanged. Choose once a bounded continuous even 0≤b≤1 that is constant near zero and agrees for y≥1 with
$$
 b(y)=\frac{1+\cos[(\log y)^2]}2 .
$$
The transition below 1 can be any continuous one (it may even be identically one there), and the key feature is that b has no limit at infinity. Let (a_n=\sqrt{2\pi n}), (L_n=e^{-a_n}) in fixed dimensionless measurement units, and choose a nonnegative smooth compact log window φ for which \(\int m(t)\phi(t)dt\ne0\). Such a window exists since m is a nonzero real signed L¹ density. Take the admissible two unknown profiles
$$
 h_n^\pm(x)=\tfrac12\pm\epsilon\phi(\log|x|)
          \cos(2a_n\log|x|+(\log|x|)^2),
 \qquad h_n^\pm(0)=\tfrac12 .
$$
For sufficiently small fixed ε these are between 0 and 1 and their differences stay separated in logarithmic L² and sup norm. Unmasked old responses converge to each other uniformly over all x: exactly the earlier Riemann–Lebesgue argument, with smooth compact envelope φ(t)exp(it²) centered at the growing frequency 2a_n, applies.

On the compact support of φ and all sufficiently large n one has (e^{a_n+t}\ge1) and
$$
 b(e^{a_n+t})=\tfrac12[1+\cos(2a_n t+t^2)].
$$
Multiplying the two physical observations by their common known L_n diagnostic therefore gives a profile difference equal to the sum of the nonoscillatory function εφ(t)/2 and two modulated compact windows. This is just cos²=(1+cos(2·))/2, and is exact pointwise on the support for large n. The modulated terms again tend to zero uniformly after the actual ratio convolution. The nonoscillatory term gives nonzero old response at x=1, namely ((\epsilon/2)\int m(t)\phi(t)dt). One may also detect it in a **raw full physical amplitude** with a fixed A>1, known exterior profile satisfying g(A)−g(x)≠0 near x=1, and a fixed continuous even shared marker supported in a sufficiently small annulus around |x|=1 (δ<A). The old response of φ is continuous near x=1 and has a nonzero sign there, so the outer integral tends to a nonzero value. This uses no unbounded normalization or ideal width derivative.

At each individual L_n the new log kernel is still an absolutely continuous finite signed law; it acquires no evaluation atom. But the family (m(t)b(e^{a_n+t})) cannot be L¹-compact, otherwise uniform Riemann–Lebesgue would force the displayed demodulated old responses at x=1 to vanish. A finite number of such widths still has no high-frequency inverse because each fixed mask has an L¹ kernel. The counterexample uses a different test at each chosen frequency and a deliberately oscillatory known multiplier. It does not repair passive observation without diagnostic control, does not contradict the finite-limit compactness of Gaussian/tent families, and supplies no single uniformly stable continuum inverse.

Replay check_rank5_chirp_mask_compactness_counterexample.py checks the fixed-shape width calibration via numerical direct integration for a synthetic signed smooth log law. The analytic argument above, not that numerical model, establishes the physical distinction.
