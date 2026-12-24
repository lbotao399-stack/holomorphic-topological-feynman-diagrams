# Analytic edge charts for the all-source positive linked DN proof

These are analytic edge estimates, not finite native sign replays. Their input is the exact positive Gamma/Laplace model for the native modes, the centered adjacent Gamma estimate, the two-count Poisson posterior comparison, and the compensated right modal derivatives. See the [positive Gamma/Laplace representation](../ht-dn-linked-eventual-native-curvature/POSITIVE-LAPLACE-SOURCE.md), [reference constants](../ht-dn-linked-eventual-native-curvature/BESSEL_REFERENCE_CONSTANTS.md), and [centered slope comparison](MODAL_SLOPE.md). All displayed decimal constants are rational outward bounds.

## Source interval [86,112], left edge X≤1/5

### Bounded z=λX/2≤4
Use λ112 two-count Poisson coupling, sharper latent polynomial variance, and centered Laplace proof. With λ≥86 and z≤4, κ≤4/82, (L-t/2≤.513z). Low cutoff j0=ceil(λ/4) has probability <.001 via J≥st U−2, Poisson threshold fraction (λ/2+4)/sqrt(λ(λ−8))<.575 and I(.575)>.106. Upper high j>.8λ gives P<.00000421 and E[(j+2);high]<.000299 by Poisson tilt8/5 (rate >.152). For actual same-j categories, upper p2 sharpened: β=κ/[W²(1+κ)] times [(κ+sqrt(2/(λ/4−.5)))²+.001(1+κ)^2], then p2≤β/(1+β) by Jensen on concave logistic of mode ratio a2L2/(a0L4). Note e1/e2 reference bounds as in λ112; choose center .119 on z≤4. Absolute categorical RMS <.386 there (low/mid e1≤.438,e2≤2.798 and p2<.0066, high tail as above). Deterministic RMS with clip <.300z from centered norm sqrt(λ/4+.136)+2+.513z and adjacent d(j)≤.900 at j≥λ/4. Shape mean ≤.646 and geometry ≤−.9057z. Thus convex upper −.9057z+.646+(.300z+.386)^2 is strictly negative on [2,4].

Tighter z≤2 bounds: center .0065, low/middle e1≤.213,e2≤2.389,p2<.00273; shape <.442, categorical RMS <.242 and deterministic including clip <.265z; geometry ≤−.9296z. Then curvature upper −.9296z+.442+(.265z+.242)^2 is strict negative on [.72,2]. Weighted slope on z≤.72 remains >0 by 1−z−3X minus Laplace/endpoint losses (respective linear coefficients bounded .224,.012).

### Moving left z≥4, X≤1/5 on finite λ≤112
Here moving means X≥8/112> .07. On each slab [a,b], t is between t0 and T0, exact t0≤max(86,8/b)sqrt(1−b), T0≥112sqrt(1−a). H=tX≥H0≤max(86a,8)sqrt(1−b). Use clipped ref at ceil(t/4); lower count tail <.0004 by J≥st U−2 and t≥76 giving Chernoff threshold fraction≤.553 and I(.553)>.119. Normalized clip RMS <.010 by same previous formula with ε=.0004, t≥76, X≤.2. Modal baseline A bound is the same as λ112 with β-coupled norm and upper d below.

At typical j≤.8t, use e1 upper d1=min(1+κ,2κ+2κ²+κ sqrt(2(.8T0+2)/3)), e2 upper d2=min(4−3κ+2κ²,2+κ+2κ²+κ(sqrt(.8T0+1.5)+sqrt(2(.8T0+2)/3))). Use right endpoint κ_b except decreasing first term in d2 evaluated at κ_a. These use actual finite upper t, unlike previous worst-case W bounds. Category center c=(d1−.2)/2, F=(d1+.2)/2, E=d2−c. For high j>.8t, bound P≤P0=2exp(−.152 t0), high weighted E[(j+2);high]≤(.8t0+2)P0 (decreases for t≥76). Thus high partial RMS ≤Hh=(2+κ+2κ²+|c|)sqrt(P0)+2κsqrt((.8t0+2)P0). Sharpen p2 via same logistic bound with all-j `κ/[W²(1+κ)]·[(κ+sqrt(2/(t0/4−.5)))²+.0004(1+κ)^2]`. Then B²≤[F²+p2(E²−F²)+Hh²]/H0. Source independent finite rows (a,b,t0,T0,H0,d,p2,d1,d2,P0,A,B), each rational conservative:
 (.07,.08,95,109,7.67,.84337,.00489,.40812,2.75887,.00000108,.2428,.12842)
 (.08,.1,81,108,7.58,.93615,.00763,.51485,2.95567,.000009,.28433,.15691)
 (.1,.12,80,107,8.06,.94394,.01003,.6236,3.15548,.00001048,.31255,.17784)
 (.12,.14,79,106,9.57,.95191,.01282,.73444,3.35841,.0000122,.33877,.18798)
 (.14,.16,78,104,11.03,.96008,.01603,.8444,3.55772,.0000142,.36341,.19890)
 (.16,.18,77,103,12.46,.96845,.01973,.95924,3.75426,.00001653,.38677,.21092)
 (.18,.19,77,102,13.93,.96845,.02167,1.01566,3.72286,.00001653,.39708,.20752)
 (.19,.195,77,101,14.66,.96845,.02269,1.04207,3.70713,.00001653,.40211,.20603)
 (.195,.20,76,101,14.99,.97703,.02397,1.07244,3.69925,.00001924,.40882,.20835)
Then normalized curvature ≤(A+B+.010)^2+(.25+8κ+2κ²)/H0+2.001/t0−.5<−.0027 at all rows. Use exact rational squaring and exponential Taylor lower for P0 in offline audit (table generated with rounded upward bounds, not sampled signs).


## Source interval [86,112], sharpened clipping and right edge X≥319/320

**Left clipped-reference clarification.** The coarse low-count bound .001 quoted in the bounded-left estimate above is intended for the logistic p2 estimate, not enough when inserted in the clipped-M4 residual. Let z0=2 or 4, λ≥86, z=λX/2≤z0, t=λ sqrt(1−2z/λ). The two-count posterior comparator gives low event ≤2 exp(−.106 t), since (λ/2+4)/t≤.575 (check at λ=86, z0=4 by exact squaring), and I(.575)>.106 for I(r)=1−r+r log r. Use t>83.97 at z0=2 and t>81.9 at z0=4. Thus retain pclip<.000273 or .00034 respectively (2 exp(−.106·83.97)<.000273, 2 exp(−.106·81.9)<.00034). Exponential checks use positive Taylor lower sum through degree 70; the log check uses −log r=2Σv^(2k+1)/(2k+1), v=(1−r)/(1+r), and a geometric upper remainder.

With d_j≤.900 and the λ112 centered reference formula, deterministic RMS/z ≤ (2/λ)·1.45·(sqrt(λ/4+.136)+2+.513z0) + [2/(λ−z0)]·2 sqrt(2(λ/4+3.5)) sqrt(pclip). Both terms decrease in λ≥86, so use λ=86. Exact upper square roots are 4.652,7.072 and .01653 or .01844. Result <.26448 (z0=2) or <.29987 (z0=4), justifying .265z or .300z. The note's other bounds then give four strict convex endpoint guards −.03999616, −.821216, −.193204, −.461404 (rational). Slope at z≤.72 lower by 1−z−6z/86−.224z−.012z>0. For moving-left z≥4, X≥8/112> .07 and the nine clipped slabs close at X=.2. Independent directed BigInt arithmetic verified t0,T0,H0 by squares, p2 logistic, d1,d2, high-event P0 by positive exp Taylor, and A/B via radical bounds rounded upward at 10^-12. The positive clip contribution here is at most sqrt(.2)/1.8·2 sqrt(2(.25+3.5/76)) sqrt(.0004)<.00765<.010. Worst final normalized guard is <−.00270507809 (on [.195,.20]); all nine are <−.0027. The modal adjacent d_j row bounds are inherited.

**Right seam robust bound (no optimized 541 term required).** u=1−X≤1/320, t=λ√u≤112/√320<6.262, normalized reference J weights proportional to (t²/4)^j/[j!(j+2)!]. Birth rate b_j=(t²/4)/(j+3) decreases, so stationarity yields Var J=E J+Cov(J,b_J)≤E J. Reference is likelihood dominated by half even-conditioned Poisson via termwise adjacent ratios, hence E J≤t/2. Write ρ=u² q_ref R and R=E B_J(X), where original native Gamma modal compensation gives B_j(1)=1, |B'_j|≤46/(j+1), |B''_j|≤2500/(j+1). Thus R≥1−46u≥.85625, |B_j−1|≤46u/(j+1). Set a=D_X log u=−X/u and μ=E J, σ²=Var J. Exact two differentiations give
u² D_X²R = u² E D_X² B + 2u² a Cov(D_XB,J) + u²(D_X a) Cov(B,J) + u² a² E[(B−1)((J−μ)^2−σ²)].
Here u²|D_X a|=X; no smaller scaling assumed. The four absolute bounds use e≤1, d≤sqrt(σ²)<1.78, H≤2σ²<6.27 and yield
u² D_X² log R ≤ u [u·2546 + 46(3·1.78+6.27)]/.85625 <634u.
Meanwhile u² D_X² log q_ref = X² σ²−Xμ≤0 and u² D_X² log(Xu²)=−2X. Since 634/320 < 2·319/320, whole right seam is strict. At u=0 use polynomial endpoint C/q²=−2 or its limit. This audit is valid on both closed X seams and all λ in [86,112], not the full signed carrier.

The general d lemma is stated explicitly in [the adjacent modal slope appendix](MODAL_SLOPE.md): d(j)=(5√2/2)(j+5/2)^(3/2)/(j²−1/4), decreasing for j>1/2. With j=t/4 its square is exactly 50(t+10)^3/(t²−4)^2. Exact integer cross multiplication independently validates .900 at t=86 and every recorded moving-left d row (t=95,81,80,79,78,77,76); no rounded d is relied on without this guard.

## Source floor 112

### Shape refinement and bounded left z≤6
For the r1 latent polynomial of degree 2, its quadratic atom probability is at most 2κ (bound by ratio to linear atom). Its log variance is ≤E[(I−.5)^2]=.25+2P(I=2)≤.25+4κ. The r0 polynomial variance ≤.25, r2 zero. Together with common outer and coordinate positive corrections this bounds mean shape loss by M=.25+8κ+2κ². All other bounded-left reference formulas are as in λ300 and λ200, except use two-count posterior norm. Write ν=t/2,L=λ/2. From two-count coupling ||J−L||₂≤sqrt(λ/4+.136)+2+.515z since X≤12/112, and E J≥ν−2.001 for all t here. At j≥λ/4≥28 the d_j bound is <.760. For low clipping use P(J<λ/4)≤2 P(Pois(t)<λ/2+4)≤2 exp(−.111·105)<.000018, since t≥sqrt(λ(λ−12))≥105 and threshold fraction ≤.567; I(.567)>.111 by elementary log bound. For upper comparison j>.75λ, Chernoff with tilt 1.5 and rate 1.5 log1.5−.5>.108 gives probability <.000012 and E[(j+2);high]<.00104 at λ=112. Both bounds improve as λ grows.

For z≤6, κ≤6/106, good adjacent inverse moment <.248, so use exact bound p2≤2κ[(κ+sqrt(2/(λ/4−.5)))²+.000018(1+κ)^2]<.01206; no p1 upper is needed. On j≤.75λ, e1∈[−.2,.549] and e2∈[0,3.016], center .1745. High bound as in λ250 gives total categorical RMS <.487. Deterministic combined mean/RMS including clip <.257z, using .760 Lipschitz factor and bound 2sqrt(2(λ/4+3.5)) for clipped M4. Shape M<.710 and geometry ≤−.90908z. Hence −.90908z+.710+(.257z+.487)^2<0 on [2,6] by endpoints and convexity.

For z≤2, κ≤2/110 gives p2<.00302; e1 upper .175, e2 upper 2.325, center −.0125, gives total categorical RMS <.228. Deterministic RMS <.2061z; shape <.397, geometry ≤−.94587z. Upper −.94587z+.397+(.2061z+.228)^2<0 on [.75,2]. Below .75 discard favorable polynomial and common prefactor; slope lower bound 1−z−3X−Laplace loss−endpoint remains strictly positive (κ≤.75/(112−.75), Laplace coefficient ≤2sqrt(2(56+2.5))/(112−.75)<.195 and endpoint coefficient <.0092).

### Moving left z≥6 to X≤13/50
t≥96, and two-count coupling with Poisson Chernoff at J<t/4 gives P<.00002: threshold fraction ≤.5+4/96<.542, I(.542)>.126, so bound 2exp(−.126·96)<.00002. Clip normalized RMS <.0025. In moving-left table of λ300 replace reference H by same lower tX bound with max(112a,12), replace shape M by .25+8κ+2κ² and mean bias 9/4 by 2.001. Deterministic A becomes
 A=[1+d(t)·2(1−X)/(2−X)^2]sqrt(X)·(sqrt(.25+.136/t)+1/sqrt(t)).
All categorical B formulas unchanged except low-tail .00002. Rows (a,b,t0,H0,upper d,upper p2,upper A,upper B) below; final upper (A+B+.0025)^2+M/H0+2.001/t0−.5<−.0069 in each:
 (0,.08,107,11.5,.7819,.00842,.23525,.20670)
 (.08,.12,105,11.25,.79125,.01499,.28940,.22560)
 (.12,.15,103,12.39,.80093,.02132,.32498,.22831)
 (.15,.18,101,15.21,.81096,.02905,.35761,.21931)
 (.18,.2,100,18.03,.81611,.03500,.37761,.20929)
 (.2,.22,98,19.78,.82671,.04203,.39791,.20848)
 (.22,.24,97,21.48,.83216,.04963,.41640,.20829)
 (.24,.25,96,23.27,.83771,.05397,.42578,.20369)
 (.25,.26,96,24.08,.83771,.05817,.43398,.20405)

### Ultra-right u≤1/320
Improve |B'_j|≤46/(j+1), keep |B″|≤2500/(j+1). Here κ≥319/321>.993,W<.007. The previous Gamma compensated derivative argument uses p≤(1,.0245,.000115), |p_κ′|≤(3,3.5,.033); (j+1)(1−U)≤(.054,3.857,8.927), (j+1)|U′|≤(7.660,15.320,25.533) for j≥4; weighted Σp′ correction <.91. Sum <23 in κ, multiplied by 2 for X. For j≤3 use previous uniform U_m′≤m/[κ(1+κ)] and ratio U_(m+1)/U_m≥κ/(1+κ) with even smaller W. Then R≥1−46ue>.924, because u≤min(t²/12544,1/320) and e≤2/t+8/t² maxes product at t=112/sqrt320. Positive curvature error [u²(2546e+46d)+46u(2d+H)]/.924 is bounded by 610u for t≤8, 480u for t∈[8,12], 408u above12 from previous t-dependent covariance envelopes. For t≤12 error<2X (610/320<2·319/320). For t≥12 reference upper is −2·319/320+45/16−(319/320)^2 t/4; add 408/320 and remains strictly negative already at12.


## Source floor 200

### Bounded left z≤11
X≤.11, κ≤11/189, L−t/2≤.516z. For j<λ/4, the lower β4 law gives probability <.00026: upward ratio≥13/8 through floor(7λ/20), by t²/4≥.2225λ², and geometric sum (13/5)(8/13)^19<.00026. Upper half-even Poisson gives P(j>.7λ)<.00000137 and E[(j+2);j>.7λ]<.000195 by fixed tilt 7/5, using (7/5)log(7/5)−2/5>.071 (e.g. even alternating log partial sum through degree 10) and evaluate decreasing bounds at λ=200.

Adjacent M4 change at j≥λ/4≥50 is <.539 from prior exact lemma. Clipping common reference at j0=ceil(λ/4) and using κW/X≤1/2 yields deterministic RMS <.210z through z≤11, <.157z for z≤3, including clip loss κ·2sqrt(2(λ/4+3.5))sqrt(.00026). For z≤11, good adjacent inverse moment ratio <.2593, so p1<.779,p2<.00787. At j≤.7λ, category shifts e1∈[−.2,.690],e2∈[0,3.324]. Center .245; square partial RMS ≤.445²+.00787[(3.324−.245)^2−.445²]. High-j RMS bounded by (2+κ+2κ²+.245)sqrt(.00000137)+2κsqrt(.000195)<.005. Total categorical RMS <.522. Positive shape <1.074, adverse geometry ≤−.92074z. Upper −.92074z+1.074+(.210z+.522)^2<0 on [3,11] by endpoints and convexity.

For z≤3, good ratio <.2163, p1<.650,p2<.00144. Upper e1≤.180,e2≤2.346 on low/middle j as before. Center −.010, giving total categorical RMS <.211 (rare high-j moment above). Shape <.799, mean adverse geometry ≤−.96202z. Upper −.96202z+.799+(.157z+.211)^2<0 on [1,3]. For z≤1 use lower positive polynomial score on good j≥λ/4: b=2Nκ≥z and b1=(2N+1)κ/2≥z/2, so each latent positive polynomial score ≥Wz/(2+z). Common prefactor slope exceeds worst endpoint loss here. Hence weighted slope ≥1−z−3X−[2sqrt(2(λ/2+2.5))/(λ−z)]z+(1−.00026)Wz/(2+z)>0, e.g. bound W>.994, Laplace coefficient<.145 and 3X≤.03z.

### Moving left z≥11 and X≤13/50
Use previous moving-left proof with t≥172, low-event P(j<t/4)<.00091 (3/2 upward ratios through floor(3t/8) and geometric sum 3(2/3)^20). Clip normalized RMS <.0135. As before, t0≤200sqrt(1−b), H0≤max(200a,22)sqrt(1−b), and p2 uses rare probability .00091. Rows (a,b,t0,H0,upper d,upper p2,upper A,upper B):
 (0,.07,192,21.21,.55076,.00431,.25425,.14343)
 (.07,.11,188,20.75,.55747,.00833,.31987,.15416)
 (.11,.15,184,20.28,.56443,.01388,.37486,.16697)
 (.15,.19,180,27,.57165,.02133,.42336,.15553)
 (.19,.23,175,33.34,.58107,.03124,.46787,.15092)
 (.23,.26,172,39.57,.58695,.04047,.49847,.14621)
Final rational (A+B+.0135)^2+(1+4κ_upper+2κ_upper²)/H0+2.25/t0−.5<−.012 on each.

### Narrow right u≤1/128
Improve |B'_j|≤50/(j+1), retaining |B″|≤2500/(j+1) from wider proof. On κ≥127/129>.984, W<.016, use p bounds (1,.056,.0006), |p'_κ|≤(3,3.5,.076) in m order (2,3,4). For j≥4 the same Gamma coupling gives (j+1)(1−U)≤(.123,3.996,9.160) and (j+1)|U′|≤(7.872,15.744,26.240). Sum derivative decomposition with weighted common correction .91, giving <25 in κ, hence <50 in X. For j≤3 use direct shape recursion U_m′≤m/[κ(1+κ)], e2≤.016·1.025, U_(m+1)/U_m≥κ/(1+κ), yielding an even smaller aggregate. Full second derivative bound inherited on larger chart.

With u≤min(t²/40000,1/128) exact e shift gives R≥1−50ue>.945 (max at t=200/sqrt128, use 2t+8<43.36 in bound). Exact centered formula now uses error [u²(2550e+50d)+50u(2d+H)]/.945. From λ300 low-t moment envelopes this is <640u for t≤8, <504u at 8–12, and <434u for t≥12 (use H/d envelopes 12–20,20–40,40+ separately). Below t12 negative fixed baseline dominates: maximum error 504·144/40000=1.8144<2X. For t≥12 Bessel base ≤53/64−(127/128)^2t/4. On [12,18] add 434t²/40000 and check convex quadratic at endpoints; for t≥18 add 434/128, and strict negative at 18 decreases thereafter.

