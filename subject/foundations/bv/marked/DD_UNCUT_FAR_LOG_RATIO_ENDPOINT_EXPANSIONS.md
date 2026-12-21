# Full native far-ratio endpoint expansions of the named DD density

Let g(u) be the actual signed DD density in u=log|x1/x0|, with both real branches and all conductance integrations included. There exist finite real covariance moments C_-, C_+ such that
  g(u)=C_- exp(3u)+o(exp(3u)) as u→−∞,
  g(u)=C_+ exp(−2u)+o(exp(−2u)) as u→+∞.
The coefficients are explicit below; the active pieces are strictly positive, but the named active-minus-two-mixed coefficients may in principle vanish or have either sign. Therefore the displayed powers are rigorous upper decay rates and coefficient expansions, not an assertion of sharp nonzero exponents or a full sign. No far conductance windows are imposed.

## Exact coefficient functionals at fixed native Gaussian

In both charts put x=x1 and y=x0 after the established canonical labeling, p(x,y) the centered endpoint Gaussian density at fixed times, and D=Cov(x,y)/det Cov its exponent cross coefficient. Let κ=0 for the active chart and κ=l=1−t in the mixed units Var X=1. Independently average the Gamma parameter in fλ. Then the two coefficient functionals, before the outer positive native time integrations, are
  c_-(times,λ)=4D∫_R y⁴ f'_λ(|y|)p(0,y)dy,
  c_+(times,λ)=4D∫_R |x|³ fλ(|x|)(1−κx²)p(x,0)dx.
For either named label the two endpoint coefficients are the integral of the active functionals with source-native active time weights, combined with minus or plus twice the integral of the actual mixed functionals with source-native K_t(r)drdt. The same bounds apply to both combinations. These formulas fix the normalization of the fold; the exterior scalar is not included.

For w=|x/y|↓0 pair the ratios x=±wy at fixed y. The ear is odd under x↔−x, and at +wy equals fλ((1+w)|y|)−fλ((1−w)|y|)=2w|y| f'_λ(|y|)+o(w). The Wick factor is even and tends to one. The Gaussian difference p(wy,y)−p(−wy,y)=2D w y² p(0,y)+o(w), and the ratio change gives Jacobian |y|. The folded ratio density is consequently w² c_- plus higher order, while log-density multiplies by w. For w=|y/x|↓0 the ear is odd in y; at +wx it is fλ((1+w)|x|)+fλ((1−w)|x|)=2 fλ(|x|)+o(1). The Gaussian difference is 2D w x²p(x,0)+o(w) and the ratio Jacobian is |x|. This gives folded ratio density w c_+ plus higher order, and log-density again multiplies by w.

## Uniform domination through the conductance degenerations

In mixed units x=X−tζ/2,y=X+(1−t/2)ζ with independent X~N(0,1), ζ~N(0,4r), so
  p(x,y)=(4π√r)^(-1) exp{−([(2−t)x+t y]²+(y−x)²/r)/8}.
The physical support is 0<r<1/[t(1−t)], and the positive native kernel K_t(r) obeys K_t≤C c_t r/(1+t²r)^4, c_t=O(t²) at zero and O((1−t)^(-1/2)) at one. It follows that ∫∫ K_t(r)√r drdt<∞: for t≤1/2, r<2/t and the bound is O(t^(-1/2)) after integrating r; for t≥1/2 the rational denominator and integrable c_t suffice.

At the x/y→0 endpoint the two one-dimensional precisions are k±=[t±(2−t)w]^2+(1∓w)^2/r. For w≤1/8 and t≤1/2 their difference has magnitude ≤Cw/r since tr≤2; k_min≥c/r. Moreover w²/k_min is uniformly bounded: when t≤w/2 use |t−(2−t)w|≥w/2, and when t>w/2 use w²r≤2w²/t≤4w. The sign-paired ear satisfies |fλ((1+w)|y|)−fλ((1−w)|y|)|≤Cw uniformly even in λ, by |q f'_λ(q)|≤1. Use the elementary exponential difference estimate |e^(−k+ y²/8)−e^(−k− y²/8)|≤|k+−k−| y² e^(−k_min y²/8)/8. The integral of |y|³ with this Gaussian costs C k_min^(−2); the absolute Wick factor adds at most a constant times 1+w²/k_min. Thus the signed folded density divided by w² is bounded by C√r uniformly in t,r, including the nonuniform t→0,r→∞ regime. For t≥1/2 both precisions are ≥c(1+1/r) and their difference is O(w(1+1/r)), so the same bound follows (indeed C min(√r,r^(-1/2))).

At the y/x→0 endpoint the precisions are k±=[(2−t)±tw]^2+(1∓w)^2/r. They are ≥c(1+1/r) for all t and the difference is O(w(1+1/r)). The ear is bounded by two, the Wick factor costs 1+l x², and the same Gaussian difference estimate gives a C min(√r,r^(-1/2)) bound on the folded density divided by w. These majorants are independent of λ; they justify integration over the Gamma and all mixed native times by dominated convergence in both expansions.

The active Gaussian in S=x+y,T=y−x coordinates is proportional to exp(−h S²−T²). At either endpoint its ratio paired precisions are uniformly comparable to 1+h, their difference is O(w|1−h|), and combining the Gaussian integrals with its normalization √h bounds the respective normalized folded densities by C√h/(1+h), uniformly in λ. The weight 3(1+h)^(-4) is integrable against this. The same D sign is sign(1−h) in both functionals because κ=0; all their other factors are strictly positive. The exact active h↔1/h reciprocity at any fixed ratio implies the coefficient functions are antisymmetric under inversion, so pairing with the native h density gives a strict positive integrated active coefficient in both endpoints.

This proof resolves the previously open issue of uniformity behind the formal fixed-shape R^(−3) narrow DD marker: the fully native signed ratio density is indeed O(w²) in the corresponding folded w=|x/y| coordinate, with the displayed exact coefficient. It does not determine the relative sizes or signs of the two mixed covariance integrals, and does not imply the full named constant-profile sign.

## Consequence for the original zero-centered Gaussian narrow-width limit

The exact small-ratio expansion gives R³ O(R)→(√π/4)C_- for the actual uncut old response O(R)=∫exp(−R²w²)dμ(w), w=|x/y|; the Gaussian tail outside a fixed w neighborhood is controlled by the finite signed total variation. In particular O∈L¹(0,∞), so for a compact continuous even exterior effective weight W with value W(0), its zero-centered old Gaussian width L response has expansion
  ∫ W(x)O(|x|/L)dx = 2 L W(0)∫₀∞O(R)dR+o(L).
The coefficient integral is (√π/2)∫ w^(−1)dμ(w) by Fubini, absolutely in the folded signed measure since its density is O(w²) near zero. Thus there is no DD analogue of the NN L log(1/L) leading term with W(0)≠0. Its unknown signed inverse-ratio moment, not a fixed-shape coarea value, controls these original narrow profiles. If instead W(x)=a x²+o(x²) near zero, with bounded compact support, the logarithmic matching gives 2a(√π/4)C_- L³ log(1/L)+o(L³log(1/L)). Proof is the usual split at x=ML and a fixed small radius, using O(R)R³→(√π/4)C_-. None of these signed coefficients is known nonzero for the named total by the present estimates.
