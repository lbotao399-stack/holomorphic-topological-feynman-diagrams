# A whole right-isosceles source family with both angular signs

For each true K5 right-isosceles source a=(0,−r,ir) with 3/4≤r<1, there are explicit finite orientations with strictly positive and strictly negative mode-one signed density. This is the same source shape with two different placements. Its full physical radial-Haar integral is strictly negative by the independent all-right atlas, so neither a pointwise no-positive theorem nor inference from one placement can hold even on this non-equilateral family. Both pointwise signs persist at the same fixed orientations under any individual true hyperbolic source moves of maximum ε=(1−r)^5/10^6, giving genuine nearby scalene examples as well. No pointwise atlas or numerical search is needed.

## Orientation and score notation

Let δ=1−r, true leg R=log((1+r)/(1−r)), C=cosh R=(1+r²)/(1−r²), true hypotenuse H with cosh H=C². Set finite boost v=δ²/6, so 0<v≤1/96. At exterior z=i, for Cayley λ=(1−a)/(1+a), write A=Re λ, B=|Im λ|, Q=|λ|², K=(1+v²Q)²−4v²B². Then magnitude of real projected coordinate is g=atanh(2vB/(1+v²Q)); its sign follows the common orientation convention and an overall reversal is immaterial. Marked weight relative to apex 0 is
    W_j/W_0=[β(opposite_j)/β(H)]·A_j^(−1/2)·(K_j/K_0)^(1/4),
with K_0=(1+v²)². Actual positive common source factor and phase are consistently omitted. Signed per-mark score is S_j=cosh X_j cosh Y_j−cosh(3Y_j/2), with X_j=l_j−(l_k+l_m)/2 and Y_j=l_k−l_m.

## Strict negative placement

Do not rotate the source first. For long tip −r and apex 0 projected positions both vanish; far tip ir has nonzero magnitude g. Its positive score is cosh g−1, and each tied mark has score −sinh g sinh(g/2)=−cosh(g/2)(cosh g−1). We show far weight W_F<W_0. First e^H>e^R C, since 2C²−e^R C−e^(−R)/C=e^(−R)(C−1/C)>0: compare cosh H to cosh(log(e^R C)). Then β(R)/β(H)≤exp((R−H)/2)<C^(−1/2) (J1 decreases in its argument m), while A_F=1/C and K_F<K_0 (Q_F=1, B_F>0). Therefore the weighted signed score is strictly negative, in fact magnitude ≥W_L (cosh g−1).

## Strict positive placement by tuning the light projected median

First rotate by angle −2atan u, u=δ²/(8r), then use same z=i and v. The tips are now −r(c−is) and ir(c−is), c=(1−u²)/(1+u²), s=2u/(1+u²), both in upper half plane. Write L for first, F for second. Exact common-sign projection magnitudes use
    B_L=1/[2(1+k)],  k=(1−r²)²/(64r²)≤49/9216;
    B_F=2r(1−u²)/[(1+r²)(1+u²)+4ru].
Here 497/1000<B_L≤1/2 and 94/100<B_F≤1 using u≤1/96, 2r/(1+r²)≥24/25, 4ru/(1+r²)≤1/50. Also v²Q_L≤(1−r²)²/36≤49/9216, since Q_L≤((1+r)/(1−r))², and Q_F≤1 (positive real part of far tip). For x∈[0,1), x≤atanh x≤x/(1−x²). It follows that g=g_F<.022 and s0=g_L/g satisfies .49<s0<.535, by comparing x_L/x_F and using x_F≤1/48, x_L≤1/96. The positive orientation orders the three projections (up to common reversal) as 0,s0 g,g.

Long tip weight: D_L=|1+a_L|²=δ²(1+k)/(1+u²) and e^(R−H)<1/C. Thus W_L/W_0≤sqrt(D_L/(1+r²))·(K_L/K_0)^(1/4)<.21, using K_L≤(1+49/9216)². Far weight: |1+a_F|²≥1+r², hence A_F^(−1/2)≥sqrt C. Also e^H<2C² and e^R≥(49/25)C, so exp((R−H)/2)sqrt C>sqrt(49/50)>.98. The J1 ratio ≥sqrt(1−e^(−2R))≥sqrt(48/49)>.98, and K_F/K_0>.998 since v≤1/96, B_F≤1 and Q_F≥0. Consequently W_F/W_0>.9. This creates light median and two substantially heavier extremes.

For either extremal mark |X|≥.732g and |Y|≤.535g. For |y|≤.022, cosh(3y/2)−1≤[(9/8)y²]/[1−(3/16)y²]≤(7/6)y² by series. Consequently outer score ≥X²/2−(2/3)Y²>.077g², whereas median score ≥−(2/3)g². Total signed score >[.077(1+.9)−.21(2/3)]g² W_0=.0063g² W_0>0. This construction tunes the antipodal-near tip to be the projected median rather than the high-tilt extreme.

## Open, genuinely non-right and scalene shape fiber

In both placements g>.31δ² by B_F≥.94 and Q_F≤1, or unrotated B_F≥.96 and Q_F=1. For the negative placement also W_L/W_0>.68δ: use e^(R−H)C>49/50, J1 ratio≥sqrt(48/49), long A_L^(−1/2)=sqrt(δ/(1+r)), and K_L≥K_0, giving W_L/W_0≥sqrt(24/25) δ/sqrt(1+r²)>.68δ. Hence negative magnitude >.032δ^5 W_0, and positive magnitude >.0006δ^4 W_0. At either placement the unsigned row sum is <7W_0: each mark sum of absolute terms is cosh X cosh Y+cosh(3Y/2)<3, since |X|,|Y|≤g<.022, and weights sum <1+.21+1.02. The far upper weight at the positive placement follows from e^(R−H)<1/C, D_F/(1+r²)≤1+1/50, K_F≤K_0; the unrotated far upper is <1. The long upper <.21 works in both.

At each fixed placement independent actual source point moves by ε change every unsigned row by at most ratio e^(±14ε); the same phase is positive when discarded pointwise. For ε=δ^5/10^6 the total change is bounded by 7W_0(e^(14ε)−1)<105ε W_0, smaller than either signed margin. By continuity in orientation both signs occupy open sets of positive Haar measure. The [baseline right-family full Haar theorem](K5_RIGHT_ISOSCELES_ALL_RADII_HAAR_SIGN.md) independently gives a strictly negative full average for the unperturbed sources. Persistence of the two pointwise signs does not by itself determine the sign of the average of a perturbed source.

## Stronger threshold r≥13/20 via adjusted tuning

The same actual both-sign conclusion and all source perturbation claims hold already for **13/20≤r<1**, with v=δ²/10 and, for positive placement only, u=δ²/[4(1+r²)] in the prior rotation. This supersedes the earlier r≥.75 threshold. No numerical mesh. Define B0=2r/(1+r²), k=(1−r²)²/[16(1+r²)²], t=4ru/(1+r²). Then B_L=B0/[2(1+k)], B_F=B0(1−u²)/(1+u²+t), where
    B0≥520/569, u²<1/2000, k<11/1000, t≤δ²/[2(1+r²)]≤49/1138<431/10000.
Also v≤49/4000, v² Q_L≤(1−r²)²/100<17/5000, and Q_F≤1. Consequently B_F>7/8, g=g_F<.025, g>.174δ², and .49<g_L/g_F<.525. To obtain the last comparison multiply the exact B_L/B_F by (1+v²Q_F)/(1+v²Q_L) and bound each atanh by x and x/(1−x²). These withstand the conservative upper x≤49/2000 on both magnitudes.

Weights remain simple. As D_L≤δ²(1+k), e^(R−H)<1/C and K_L≤(1+17/5000)², one has W_L/W_0<sqrt([(7/20)^2(1+11/1000)]/(569/400)) sqrt(1+17/5000)<.30. At far tip D_F≥1+r²; exp((R−H)/2)sqrt C>sqrt((1+B0)/2)>.977, J ratio ≥sqrt(1−(7/33)²)>.977, and K_F/K0>(1−4(49/4000)²)/(1+(49/4000)²)²>.999. Thus W_F>.95 W0. Far upper W_F/W0≤sqrt(1+t)<1.03 by Q_F≤1, while unrotated far upper remains W_F<W0 exactly. Same long upper <.30 also holds unrotated.

For |y|≤.025 use cosh(3y/2)−1≤(1.125)y²/(1−3 y²/16)≤(1.13)y², so S≥X²/2−.63Y². At either extreme |X|≥.7375g, |Y|≤.525g, hence S>.098g²; median S≥−.63g². Weighted sum >[.098·1.95−.63·.30]g²W0=.0021g²W0>.000063δ⁴W0. The negative unrotated orientation is the exact tied-projection proof above with the new v. Now g>.18δ² and W_L/W0>.65δ there (use exp((R−H)/2)sqrt C times J ratio >.95, then δ/sqrt(1+r²), and K_L≥K0). Negative margin >.01δ⁵ W0. Unsigned score mass <3(1+.30+1.03)W0<7W0 at either placement (cosh argument magnitudes bounded by .0375). Physical displacement ε=δ⁵/10^6 changes each signed density by <105ε W0 ≤.00003675δ⁴W0 and <.000105δ⁵W0 respectively, below both margins. The full Haar integral of the unperturbed right family remains strictly negative.