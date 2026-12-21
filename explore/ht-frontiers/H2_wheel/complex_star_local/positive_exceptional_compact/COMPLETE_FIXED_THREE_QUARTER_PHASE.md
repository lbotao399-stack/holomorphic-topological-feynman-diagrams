# Two endpoint orientations and complement stitching at θ=3π/4

This audit concerns the fixed-phase complete principal real-cube split prescription (and common phase-stripped source convention), not an invariant analytic continuation across all phases or the outer wheel integral.

## Exact orientation, not merely an assumed reflection

The signed compact source has 15,842 nonzero integer rows. The exact cold-source check proves its invariance under
(i,j,k,l,m,n,p,q,r,s) ↦ (l,m,n,i,j,k,q,p,r,s).
In particular angular labels r,s are *not* exchanged. Swapping them as well fails. Therefore the fixed-rate numerator is exactly invariant under the physical cube map (x,y,z)↦(1−x,1−y,1−z), because the source precursor groups and stars U,V are exchanged but each unchanged angular function J_{rs}(a,b) keeps its label. The principal product U^−11/2 V^−11/2 also simply exchanges its factors. The split measure after phase stripping is positive Lebesgue measure, so the affine map contributes its absolute Jacobian one; the already extracted exterior sign is not applied a second time. In a normal chart the same principal distribution is pulled back with the same complex star value, and the vertex simplex completion is transported by reflection. There is no complex conjugation. Hence the two reflected physical cap contributions agree identically for each ε, not just in a scaled limit.

Let Pε denote the bounded first-scale transverse cap at x+y≈0, and Pε^R its reflect. Their supports are disjoint for small ε. Each approaches the same nonzero selected sector value
C3/4 = −16384·2^(3/4)(5+12i) exp(iπ/8)/14189175.
This is the nonzero iterated model value from the already proved full-height expanding matching theorem, simplified in its same branch convention. Thus the actual signed two-cap correction is 2 C3/4, not zero and not a real part.

## Interior and cap complement

Use the exact partition 1=Pε+Pε^R+(1−Pε−Pε^R). In a small neighborhood of either pure vertex, the two cap complements are the reflected versions of the previously audited local large-first-scale tube and the absolute off-tube axis estimate. The opposite cap is identically zero close to the vertex in question. Their leading-moment and regular-moment errors therefore vanish with precisely the same uniform s bounds. At compact longitudinal intervals δ≤s=z≤1−δ in the narrow tube, put w=Tζ. The two normal star centers are one unit apart, and their cut supporting lines have distance 1/√2; the companions evaluated at the opposite centers are fixed positive multiples of exp(3πi/4). The normalized Jacobians are uniformly nonzero. The caps vanish identically in this interior narrow tube for small ε. The same fixed-phase tangent moment calculation and its existing Taylor estimates thus apply directly. Off the narrow tube and away from the pure vertices, the exact limiting stars at T=0 have no zero except the separate bright and dark axes. Two coordinates must be zero for a bright axis and two one for a dark axis, so their compact collars can be made disjoint. In those collars the two small-coordinate generators are uniformly non-antipodal, the companion is bounded away from zero in modulus, and the exact pair margin five yields an integrable majorant. One may keep principal cut jumps in these absolute bounds. The remaining compact density tends pointwise almost everywhere and is bounded. Even where a cap support extends along a distant axis, its complement is bounded and tends to one almost everywhere; this does not change the dominated endpoint limit there. The T=0 finite endpoint F_end is absolutely integrable, so the caps themselves remove zero limiting F_end mass by dominated convergence.

Consequently, using the previously verified generic-angle tangent source/trace coefficients and endpoint error estimates as inputs, the two-cap partition gives the fixed-phase formula

F_fp(ε exp(3πi/4)) = −13808 i π exp(iπ/8)/567567 · ε^−1/2
+ F_end + π²(290+72i)/80640 + 2 C3/4 + o(1).

In particular, there is no contradiction with the absence of a finite correction in each *fixed regular-angle* endpoint chart; the additional selected sector arises at the exceptional direction itself and the theorem does not interchange ε→0 with θ→3π/4. This formula needs all of the prior compact source, full physical height, expanding second-scale, bounded first-scale, and cap-complement analyses, not merely one endpoint model value. No claim is made about either of the other exceptional phases.



## Phase and finite-trace replay

This computation uses the [tilted-cut tangent master](../ht-contact-H2-wheel-tilted-opposite-cut-collision-polynomial-gamma-master-2026-12-21.md) on the verified cap complement, not the generic-angle conclusion at an excluded angle. For either half-integer star separately, `Arg_{-theta}` is the angle in `(-theta-pi,-theta+pi)`. Thus `(epsilon exp(i theta) L)^(-p)` in the physical principal branch equals the positive scale factor `epsilon^(-p)` times `exp(-i p theta)` times the **rotated** branch power of L. Replacing the rotated power by the usual principal power after extracting the phase is invalid. The companion argument stays between zero and minus theta on each ray. The absolute normal Jacobian is twice the squared modulus of T. Restoring actual angular source powers and the two physical branch phases gives the singular and regular factors exp(-5i theta/2) and exp(-2i theta), respectively.

The singular quartic is holomorphic in the normal coordinate; its trace with E=exp(2i theta) carries (1-E)/2 relative to theta=pi/2. The latter benchmark is 13808 sqrt(2) pi / 567567 from the [complete split replay](../COMPLETE_SPLIT_DETUNING.md). The regular normal jet is affine in its second coordinate and has degree at most eight. In the transformed trace midpoint one gets 1-u+(s-1/2)(1+E^(-1)); the exact trace of the extra v coefficient vanishes for all s. The included regular-jet check independently regenerated that zero and the full theta=pi/2 factor (109+181i)pi²/40320 using the actual compact source. Thus the restored regular coefficient is -(109+181i)pi²(exp(-2i theta)-1)/80640, evaluated directly at 3pi/4. This check does not assume an interchange of the exceptional-angle limit and the small-width limit.

Run `python check_stitching_coefficients.py source_cache.pkl` and `python check_regular_tangent_trace.py source_cache.pkl` using the earlier locally reconstructed cache. The leading/end behavior inputs and branch cut separation are analytic. The two checking scripts verify the actual coefficient arithmetic, not the analytic patching by sampling.
