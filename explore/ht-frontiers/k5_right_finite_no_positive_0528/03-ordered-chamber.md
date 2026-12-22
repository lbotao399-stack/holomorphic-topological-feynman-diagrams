# Ordered chamber necessary conditions

This proof only uses the core lower cutoff z>3/√13. No upper shear cutoff or proximity-to-tie bound is needed here.

## Orientations and elementary weights

Axially shift apex to l0=0 and write z=|tanh h0| for its absolute signed transverse height parameter, d=sqrt(1−z²), T=tanh R, C=cosh R, k=β(R)sqrt(C)/β(H). Choose transverse-sign convention h0≥0 and axial sign toward tips where both are on same projected side; either reversal preserves signs. At apex, tangent directions of the two right legs are orthogonal. If their transverse components are p,q, their axial components have product −pq. Thus apex projected median implies p,q same sign; apex projected extreme implies p,q opposite signs (projection ties already excluded).

In any case W_tip/W0=k D(p)^(1/4), D(p)=(1−T²)(1−z²)+(z+Tp)², as proved in 02-small-radial-core.md. On [.418,.52] use k>.89, T<.82, W_tip/W0≤sqrt(1+T), W_tip/W0≥k sqrt(1−T).

* Apex median, both tips toward axis (p,q≤0): D(p)≤max(D(0),D(−1))≤1 by convexity in p, so both tips have weight ≤W0. The universal projected-median-largest score lemma proves strict negativity.
* Apex median, both tips away (p,q≥0): D terms lie between 1−T² and (1+T)². Thus tip-to-tip weight ratio ≤[(1+T)/(1−T)]^(1/4)=exp(R/2)≤sqrt(19/6)<2. Apex-to-tip ratios also <2: lower k(1−T²)^(1/4)>.89·.75>1/2 and upper sqrt(1+T)<2. Universal 2:1 score lemma proves strict negative.

## Apex extreme: away-median exclusion by an exact cone of weights

Let p≥0 and −u≤0 be away and toward transverses, p²+u²=1. Their axial components (now both positive) are u and p respectively. Write a=tanh l; explicit slopes
    a_F=T d u/(1+T z p) for away tip, a_M=T d p/(1−T z u) for toward tip.
The away tip is projected median precisely if a_F≤a_M, equivalently u−p≤Tz. In this case
    D(p)−D(−u)=T(p+u)[2z+T(p−u)]≥T(p+u)z(2−T²)≥0,
so actual median weight M is at least other tip weight F. Also tip weights sum above apex weight A, since W_away/W0≥k(1−T²)^(1/4)>.89·.75 and W_toward/W0≥k sqrt(1−T)>.89·.42. The cone M≥F≥0, 0≤A≤M+F is strictly negative on all nonconstant ordered projections: after M=1 its vertices (A,M,F) are (0,1,0),(1,1,0),(0,1,1),(2,1,1), which give strict signed negativity by median alone, the two pair-sum inequalities, and the 2:1 ratio lemma respectively. This uses the known universal lemmas at fixed projected coordinates and convexity in positive marked weights, not a geometry assumption for vertex weights. Consequently positivity requires u−p>Tz and hence median = toward tip.

## Quantified separation

In remaining annulus, z=|λ|/sqrt(4+λ²)>3/sqrt13. Since r≥.418, exact T(.418)^2·9/13>(.59)². Thus u−p>.59. This gives p<.35 because sqrt(1−.35²)−.35<.59, and u>.936. Now l_M=atanh(a_M), l_F=atanh(a_F) with 0<l_M<l_F. Since |a_F|,|a_M|≤T<.82 by true physical axial projection Lipschitz and leg distance R,
    l_M/l_F ≤ (p/u)(1+Tzp)/[(1−Tzu)(1−a_M²)] < 24 p,
    (l_F−l_M)/l_F ≤ [(u−p−Tz)/(u(1−Tzu))]/(1−a_F²) < 19(u−p−Tz).
Both inequalities use atanh derivative ≤1/(1−a_F²), atanh(a_F)≥a_F, and the exact slope difference. The constants follow from (1+.82·.35)/(.936·.18·(1−.82²))<24 and 1/(.936·.18·(1−.82²))<19.
