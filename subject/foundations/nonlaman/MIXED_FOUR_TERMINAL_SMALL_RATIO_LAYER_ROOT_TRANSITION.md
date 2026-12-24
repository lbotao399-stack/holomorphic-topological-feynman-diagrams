# Exact small-ratio collision layer root transition in y, and its large-y limit

For the actual separated source use b=1+h, t=1−hy with y>0 fixed and h→0, ξ positive on the layer scale v=(y+1)hξ/2. The general layer has the following exact positive-v root counts:
- For 3/10≤y≤1/3, **one** simple positive layer root.
- For 1/3<y≤1, **two** simple positive layer roots. The lower root merges into the endpoint v=0 as y↓1/3, with (y−1/3)log(1/v_lower)→1/3. There is no finite saddle between these regimes.
- For all sufficiently large y the layer again has **two** simple positive roots, with v_lower/(y+1)→(√2−1)/2 and v_upper/(y+1)→3/2 as y→∞.
These are layer root counts; they give nearby finite-pin root branches and count roots on fixed compact v windows for a fixed y under the previous C¹ layer convergence. No full count of additional outer-phase roots for arbitrary y, or simultaneous h→0,y→∞, is asserted.

## Exact reduced layer bracket

Modulo the same two ordinary hyperbolic Laplace masters M_i(v)=∫₀∞ e^-vz z^i dz/√[z(1+z)], the exact finite-rectangle layer extraction reduces to a strictly positive prefactor times
−P(v,y)+2Q(v,y) N(v),  N=vM1/M0,
P=8yv³−4y(y+1)v²−(12y³+22y²+8y−2)v+(3y−1)(y+1)³,
Q=−4yv²+2y²(y+1)v+(y+1)²(5y−1).
The rational rectangle replay checks this integration-by-parts reduction directly. With w=vz, N is the mean w under e^-w/[√w√(v+w)], strictly increasing in v by covariance with the increasing score −1/[2(v+w)]. Also N→0 at zero and N→1/2 at infinity. The first follows from logarithmic divergence of its normalizer and convergence of its numerator to 1; the second is dominated gamma normalization at large v.

## Ordering of comparison roots and simplicity, 3/10≤y≤1

Let w_Q be Q's unique positive root. For all y in this range P(w_Q)<0 and P'(w_Q)>0. For y≤1/2, Q evaluated at (y+1)/2 is positive and Q(y+1)≤0, so w_Q lies between these. P is strictly negative at both bracket ends, convex between them, and is thus negative at w_Q. To check its derivative there, use
P' mod Q =2(y+1)[v(6y²−4y)+9y²+7y−2].
Since v=w_Q≤y+1 and 6y²−4y<0 in this subrange, the bracket is at least 6y³+11y²+3y−2>0 (increasing and already positive at y=3/10). For y≥1/2, w_Q≥y+1, P'(y+1)>0, and P is convex afterward. Use
P mod Q = y(y+1)²[2v(y²−y−1)+5y²+2y−3].
The bracket decreases in v for y≤1 and its value at v=y+1 is (y−1)(2y²+7y+5)≤0, strictly negative at w_Q even at y=1 because w_Q>y+1 there.

P has one positive critical minimum and then rises strictly (its derivative quadratic has negative constant and positive leading coefficient). For y≤1/3 it has P(0)≤0 and exactly one strictly positive root p_+>w_Q; it is negative on 0<v≤w_Q. Therefore the layer bracket is positive through w_Q. For y>1/3, P starts positive and P((y+1)/3)<0, giving a lower root p_-<(y+1)/3 as well as p_+>w_Q. On (0,p_-), compare N against P/(2Q). The exact tensor Bernstein minimum for
(P Q'−P' Q)/(y+1)^4, v=(y+1)u/3, (u,y)∈[0,1]×[1/3,1],
is 4/3>0. Thus that ratio strictly decreases from a positive value to zero while N strictly increases from zero, giving exactly one simple lower layer root. The bracket is positive from p_- to w_Q.

For all y in [.3,1], on (w_Q,p_+) compare N against −P/(−2Q), which strictly decreases from infinity to zero because P is strictly increasing there and Q strictly decreasing. This gives exactly one simple upper layer root, and past p_+ both terms in the bracket are negative. There are no other positive layer roots.

As y↓1/3 from above the lower root v_1 tends to zero (the limiting bracket is positive on its former low-root interval). Its equation is N(v_1)=r(v_1) with r=P/(2Q)≤r(0)∼3(y−1/3). Since M0∼log(1/v) and vM1→1 as v→0, this bound first forces v_1 to be exponentially small, hence o(y−1/3); smoothness of r near v=0 then gives r(v_1)∼3(y−1/3). Thus (y−1/3)log(1/v_1)→1/3. This is an endpoint emergence of a layer root, not a double zero at any finite positive v.

## Large-y layer classification

Now within the **limit layer family**, set v=(y+1)w and let y→∞. Since N→1/2, the reduced sign bracket divided by y(y+1)^3 converges on compact w>0 to
−8w³+4w²+14w−3 = −(2w−3)(4w²+4w−1).
This convergence is C¹: the covariance expression for N'(v) bounds it by a constant times v^-2 using the Lipschitz score and uniformly bounded variance under the tilted e^-w density for v≥1. The limiting cubic has exactly the two simple positive zeros stated above. To exclude extra layer roots outside a compact w interval, note that for small w the negative constant term −P/[y(y+1)^3] is bounded away from zero and the positive part of 2Q N/[y(y+1)^3] is O(w+1/y) (0<N<1/2). For large w, the negative cubic dominates uniformly since the upper bound on the same positive part is O(w+1/y) and the other P terms are O(w²+w+1). Thus all layer roots lie in one compact positive w window for large y, and the C¹ limit certifies exactly two and their scaled limits. This sequential large-y layer theorem does not exchange y→∞ with the outer h limit of the original source.
