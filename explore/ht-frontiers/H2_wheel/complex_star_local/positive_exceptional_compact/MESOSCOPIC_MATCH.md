# Intermediate crossing counterterms and a mesoscopic physical matching window

Use the θ=3π/4 compact second-scale source and the corresponding ζ-first model. Set S=ξ+η, t=(ξ−η)/S, h=1/S−1/3. The common prefactor from the iterated model is E=exp(9iθ/2)(C/8)(4i/(9c)). The remaining projected density measure in S is S^−4 dS times FP integral of (1/S+t)_+^−9/2 f(t) on [−1,1]. Here f(t)=(w0+w1t)(B0+B1t)^−3/2 in the exact notation of that model. The cut of f is t0=−1/3.

## All nonintegrable intermediate coefficients

Set v=t−t0, M=√2/3, W0=(1−2d)/3. Near the cut the difference of the two analytic branches (positive-v minus negative-v) is J(v)=2i(W0+w1 v)(M−B1v)^−3/2. Thus its first three coefficients, divided by 2i M^−3/2, are

11/42−i/84, (199+197i)/224, −2763/1792+1629i/448.

For an analytic cut-localized jump term v^j on v>0, the singular pushforward against (h+v)_+^(1−p) is B(j+1,p−j−2) h_+^(j+2−p). To verify this, integrate using v+h as coordinate and expand v^j in powers of that variable at the lower limit. The upper endpoint is smooth in h near zero; the lower endpoint yields the beta expression by elementary algebra. Nonjump smooth terms give smooth projected functions locally, since the distribution's singular point moves inside a smooth angular test. The beta factors at p=11/2 for j=0,1,2 are 2/7,4/35,16/105. In the positive measure |dS|=S²|dh|, the prefactor becomes S^−2=(h+1/3)^2. Consequently the exact singular coefficients of density in h, after factoring E·2i M^−3/2, are

* h_+^−7/2: 11/1323−i/2646;
* h_+^−5/2: (1079+157i)/17640;
* h_+^−3/2: 1369/11760+92i/735.

Each is nonzero. Subtracting these three homogeneous distributions leaves a smooth term plus O(h_+^−1/2) as an ordinary locally integrable function. One rigorous remainder argument is to keep a fixed cut-local interval of v≥0 and expand its analytic jump into a convergent Taylor series. On a smaller h neighborhood the expansion of lower-endpoint singular coefficients converges (the beta coefficients grow at most polynomially with j by the reflection gamma identity); upper endpoints and separated smooth-cut pieces are smooth there. Terms j≥3 yield O(h_+^−1/2). There is no log in this calculation. This comparison is for the analytic homogeneous finite part; other finite-part conventions may add local distributions.

## Physical mesoscopic result with S near the overlap

Let φ(S,t) be smooth, supported in a fixed compact neighborhood of S=3 with S bounded away from 0, and restrict to the physical wedge t∈[−1,1]. Use ζ in the actual second-scale chart and a mesoscopic cutoff |ζ|≤κ/ε for a sufficiently small fixed κ>0, chosen less than √2/2. Then the actual signed second-scale split contribution tested against φ converges as ε→0 to the ζ-first projected distribution acting on φ. This establishes matching on this test-restricted stripe, not over the full cube.

To prove it, first restrict |ζ|≤Z by a smooth cutoff, where compact-chart convergence applies. In the actual remaining stripe Z≤|ζ|≤κ/ε, z/ε=√2+εζ stays uniformly bounded above and below. The exact bright normalization is Bε=(z/ε)(iξ+bη)+O(εξη); the two linear generators are non-antipodal uniformly, so |Bε| is bounded below by a fixed positive multiple of S. As an affine polynomial in ζ the exact dark normalization has nonzero leading coefficient uniformly near c and bounded constant on the compact S,t support. Consequently |Dε| is bounded below by a positive multiple of |ζ| for sufficiently large Z, without needing an absolute estimate on any pole. Branch cut jumps of these nonzero stars affect phases, not this bound.

For a physical row with q retained dark powers and total compact exponent m, all other normalized factors are bounded by constants on this stripe and its amplitude is O(ε^m |ζ|^(q−11/2)). The exact minimum doubled exponents by q=0,…,8 are (0,4,2,6,10,13,15,17,19). At q=0 this gives O(Z^−9/2), at q=1,…,4 the absolute ζ tail is O(ε), and at q≥5 the upper endpoint gives O(ε^6), because m−q+9/2≥6. Thus the actual tail is bounded by Cφ(Z^−9/2+ε), uniformly for 1≪Z≤κ/ε. For the limiting model the q=0 bound alone applies. These bounds imply the stated stripe comparison by first taking ε→0 at fixed Z then Z→∞. The limiting ζ-integrated interpretation is the same analytic continuation: for initial 1<Re p<2 the local pairing with φ is ordinary absolute integration; the compact transverse finite part is its continued action, while the ζ tail is regular. In particular the S=3 intermediate counterterms are retained, not discarded.

Neither this bound nor the counterterm computation controls |ζ|>κ/ε, unbounded S, or the outer first-scale and reflected contributions. It does not establish the complete finite correction.

Replay with `python check_mesoscopic_match.py source_cache.pkl` using the locally reconstructed compact source pickle from README.md. It asserts all three coefficients and the nine row-exponent margins.