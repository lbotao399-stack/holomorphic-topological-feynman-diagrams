# The cusp minimum reaches the named ratio turn; both cusp folds form one isolated component

The correct physical finite source has one **identified connected saddle component** consisting of the two folds issuing from the certified triple cusp near (b,t,xi)=(2.9697720131,.7788169499,−1.4788902768):

- Its maximum side is the independently certified distant analytic graph, ending at its algebraic t=0 pin boundary with b_end∈(280,300).
- Its minimum side is the actual ratio-turn branch near (4.75374414,.27063949,−3.05211729), ending at its separately enclosed algebraic t=0 boundary near (b,xi)=(4.4176125113,−3.0745393556).

This is a component both in the finite saddle locus (b,t,xi) and in its (b,t) projection. It lies at b≥b_c, so the previously verified fold near b=1.4 is on a different component. This does not classify all components or assert that this minimum arm has exactly one ratio turn.

## Physical signs and exact replay

Use F_s and D=F_s,xi−F_s from the correctly normalized separated source, where a positive phase-independent factor relates F_s to the physical F. Put G_s=e^(−xi)F_s and z=1/b. The direct raw physical coefficient times (1−qx)^2 over the common inverse-three-halves kernel is symbolically checked against the shifted-power implementation. For efficient rigorous Bernstein bounds, center the tilt series at qx=.3 and the phase exponential at xi=−2.5. The tilt uses degree 60 with |(qx−.3)/.7|≤3/7 and the omitted factor .7^(-3/2) is a constant positive normalization. The phase exponential splits into the fixed series exp(−2.5 xw) of degree 36 and the moving series exp((xi+2.5)xw) of degree 24; the factors xi^j are expanded in the same centered phase. Tilt, phase and first derivative remainders are bounded by the explicit rational guard below 10^(-6), using the exact raw polynomial numerator norms, positive denominators, and central-binomial moments. Coefficients and Bernstein signs are rational or integer, with printed decimals only diagnostics.

The replay certifies F_s,z>0 in the entire continuous box b∈[2.965,4.82], t∈[.270,.780], xi∈[−3.60,−1.33]. Therefore any stationary minimum height in these charts strictly decreases with b. All these physical pins have C>0 and a strictly decreasing pushed density, so G_s'' has one positive-to-negative sign change and a phase derivative bracket D(a)<0<D(c) isolates the unique strict local minimum.

## Exact cusp minimum and intermediate connection

The previous certified stationary-inflection threshold is a strictly decreasing analytic t_g(b) through the actual cusp, and its gate height is strictly increasing through zero. For .742≤t<t_c invert that gate to find b_g(t)>b_c. This lies below b=3.25 since the threshold at b=3.25 is below .734. At the gate the inflection phase lies in [−1.68,−1.33], where D=0. The new exact sign D_z<0 on the whole relevant gate strip means that raising b at fixed t and fixed gate phase makes D positive. Since the exact phase test D(−3.60)<0 holds throughout 2.965≤b≤3.35, .742≤t≤.780, it follows that for b just above the gate and all the way to b=3.35 there is a unique minimum between those phases. Its height starts at the strictly positive gate height, strictly decreases in b by F_s,z>0, and is negative at b=3.35 (the certified witness phase −2.25 is between the negative and positive derivative tests). This produces exactly one analytic minimum fold b(t) above the gate. At t=t_c the gate height is zero, so by compactness and monotonicity the crossings tend to the actual triple and its local minimum side as t approaches t_c from below.

The finite ladder uses the following t and b fences; each has its own two rational phase endpoints and fixed negative-height sample in the replay:
- [.270,.400] × [4.60,4.82]
- [.400,.500] × [4.38,4.71]
- [.500,.580] × [4.09,4.49]
- [.580,.650] × [3.76,4.20]
- [.650,.673] × [3.63,3.85]
- [.673,.695] × [3.51,3.73]
- [.695,.717] × [3.38,3.60]
- [.717,.730] × [3.29,3.46]
- [.730,.739] × [3.24,3.36]
- [.739,.742] × [3.215,3.30].

In every ladder fence the exact opposite phase derivative signs isolate the same unique minimum; F_s is positive throughout the phase interval at the lower ratio edge, and a fixed phase within the bracket has F_s<0 at the upper ratio edge. Strict decreasing minimum height in b yields one ordinary crossing as an analytic b(t),xi(t) graph. On common t edges adjacent b ranges overlap, the actual stationary minimum is the same throughout the overlap, and strict decrease and opposite ratio-edge signs identify the crossings. At t=.742 the gate ratio is below 3.21 since t_g(3.21)<.734; the last ladder ratio interval [3.215,3.30] is therefore contained in the valid above-gate interval. This glues exactly to the cusp minimum. At the other end the first ladder fence overlaps the already verified ratio-turn continuation [0,.272], with its ratio interval contained in that earlier fence. Thus the same minimum folds meet, and the named turn and t=0 endpoint are on the actual cusp minimum side.

## Connected-component statement

Take the union of the verified maximum and minimum paths and the cusp point. It is connected. At every ordinary point the two saddle equations define locally the unique regular analytic arc (nonzero F_xixi and either the verified F_t or F_b). At the triple their parameter minor in (b,t) is nonzero, also giving one unique local saddle arc across its two halves. Thus this union is relatively open in the physical saddle locus. Its closure in the bounded extended parameter-phase box adds only its two algebraic t=0 endpoints, which are not in the physical finite domain. It is therefore also relatively closed and is a connected component.

At every pin of this component the one-change curvature cap is three, counting multiplicity, so no other distinct double source zero can project to the same pin. Moreover, near any of its physical pins C>0 and the separated right-tail amplitude stays nonzero; the uniform tail estimates keep all physical saddle phases in a common compact interval. Consequently another projected branch cannot accumulate at this pin with a phase escaping to infinity. Any projected accumulation would have to yield the same unique saddle phase, where the local arc is already unique. This proves relative openness in the projected discriminant as well; relative closedness follows from the same compact closure with excluded t=0 ends. Both notions of connected component therefore exclude the old b≈1.4 fold.
