# N4: a unique regular first-half zero on the tight symmetric bracket

Use the original signed N4 finite-part integral and conventions in [the original first-power note](N4_ACTUAL_THREE_HALVES_BRANCH.md). In the symmetric direct-direct family e^(±iθ), rear path −1, put c=cosθ. The exact tightened J-sign endpoints in that replay for c=.901 and .902, respectively, are
[77781568550469916918246917,525774182322306366695647619] and
[−586007325205099744878011960,−136484289789621384036417354],
all numerators over 2^96 for 9J₅−J₃ with the positive common μ factor removed.

Below is the directed derivative checker for all c∈[.901,.902]. It gives in each consecutive subbox of width .0002 an upper numerator (over 2^96):
−176618030932290434520340519393,
−180110701079845963020029196182,
−183623835382677371794351521395,
−187161908205956957888168128037,
−190720844004649394781198459206.
Thus the scalar derivative is everywhere strictly negative in this bracket. There is exactly one zero there and it is simple; no global uniqueness on the longer θ path is claimed. The earlier full-box certificate proves A₁<0 there, yielding first physical power ε^3/2.

## Directed derivative audit

Differentiate the convergent Taylor-subtracted finite-part quadrature of the previous note under fixed compact parameter domains. The factor H_s(z) requires care at z=1 in s=1; use the regular product P_s(z)=(1−z)H_s′(z). Its coefficient at degree j is (j+1)h_(j+1)−j h_j for H_s coefficients h_j. For s=1 the nonconstant coefficients are negative (j h_j positive decreasing); for s=2 they are positive (j h_j negative increasing). Therefore P_s is monotone on [0,1], and its signed tail after degree B has bound (B+1)|h_(B+1)|, with extra z^(B+1) allowed at a fixed upper z<1. The coding clamps interval z to its exact geometric range [0,1] first. For the inner and middle quadrature coordinates x=c u with u independent of c, (∂c z)/(1−z)=−2/[c(x²+d²)], with its smooth endpoint interpretation at u=0. This avoids an illegal direct H_s′ bound near z=1. The outer coordinate is away from that endpoint and computes the ratio directly. Other operation derivatives are ordinary interval dual propagation.

The inner normalized Taylor tail and its derivative in c share the same Cauchy upper bound used before: for |u|=3/4, |G(u,c)|<8 and |∂c G(u,c)|<8, as follows by differentiating G=(1+u)^−1/2[1+c u/(1+c)]^(2s−5/2) on the present c bracket. The derivative integration needs only s=1,2. Uniform bounds on these transformed integrands and their c derivatives justify differentiation under the convergent integral. Direct outward cell enclosure, not a derivative estimated by finite differences, is used on each of the three quadrature segments; each has 512 integration cells. Hypergeometric tails use 56 or 96 terms beyond zeroth (threshold z<3/5); the same exact coefficient estimates as before apply with 96 in place of 384.

Finally consider the second independent physical triangle angle, the midpoint skew φ of the two direct pins, while their separation remains 2θ and the rear pin remains at π. Reflection followed by exchanging direct labels maps φ→−φ and preserves the entire stripped scalar coefficient. Hence the skew derivative of A₀ at φ=0 is exactly zero. The nonzero θ derivative (dc/dθ=−sinθ) gives full angle rank one, and the implicit-function theorem yields a local real-analytic codimension-one A₀-zero manifold with tangent the midpoint skew, retaining A₁≠0 near the symmetric root. This does not give rank two or show a second tune at N4.

## Exact standalone derivative replay


Run `node check_n4_tight_three_halves.cjs` for the value and next-coefficient checks, then `node check_n4_local_regular_derivative.cjs` for the derivative. Both replays use exact integer arithmetic with the physical range of the angular parameter enforced, and were run independently.
