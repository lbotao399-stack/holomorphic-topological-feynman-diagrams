# Quantitative onset of the actual physical cusp

Let (b_c,t_c,xi_c) be the independently certified actual finite triple and u=b−b_c. Let t_−(b) and t_+(b) denote the certified minimum and maximum fold pin coordinates from the local phase tube; let xi_− and xi_+ denote their phases. The tube continues both folds throughout 0<u≤10⁻⁷. On this explicit interval,
- 1.324 sqrt(u) < |xi_±−xi_c| < 1.458 sqrt(u), with opposite phase shifts;
- .0382 u^(3/2) < t_+−t_− < .0558 u^(3/2);
- at each t strictly between the two folds there are exactly three simple real roots of the physical source, over the entire real phase line.

The leading onset constants are sharper. Write B=b″(xi_c), M=F_b F_(xi t)−F_t F_(xi b) at the actual triple, and alpha=−F_b/F_t there. Then
- xi_± = xi_c ± sqrt(2/B) sqrt(u) + O(u);
- t_± = t_c + alpha u ± Gamma u^(3/2) + O(u²), where Gamma=(2M/(3F_t²)) sqrt(2/B).
Exact leading constant intervals are 1.388<sqrt(2/B)<1.390, −.122853<alpha<−.122517, and .02320<Gamma<.02337. Thus the full fold opening has leading coefficient 2 Gamma. On the straight tangent pin slice t=t_c+alpha u, the three phases are xi_c+O(u) and xi_c ± sqrt(6/B) sqrt(u)+O(u), with 2.404<sqrt(6/B)<2.407.

## Exact nonasymptotic enclosure

On the certified local graph parameterized by xi, write v=F_xixi and define a(xi)=−F_b/F_t evaluated along the graph. Then b′=F_t v/M, t′=−F_b v/M, and dt/db=a away from the triple. The earlier exact replay bounds dv/dxi strictly negative, F_t<0 and M>0 on the full tube; the enclosed positive product gain=(−F_t/M)(−dv/dxi) also bounds |b′|/|xi−xi_c| by using the mean-value theorem for v. The new replay checks the required second pin derivatives and computes
a′ = [F_b (dF_t/dxi) − F_t (dF_b/dxi)]/F_t²,
where the derivatives here are along the certified graph. It gives gain∈(.9419728,1.1400641) and a′∈(.02168432,.02863465) (printed decimal endpoints are enclosed by the exact replay), and both phase endpoints reach u>1.1774×10⁻⁷. Integrating the bounds for |b′| gives the displayed square-root phase bounds. Integrating the bounds for a′ between xi_−(b) and xi_+(b) next bounds a(xi_+)−a(xi_−); one final integration over b gives the displayed full pin width. These interval checks are nonasymptotic and use exact rational arithmetic.

The strict t ordering follows from a′>0. At fixed t between the fold pins, evaluate the physical gate source G at the two fixed phases of the fold endpoints (not at moving stationary points). The published strict G_t<0 on the containing phase and pin tube makes G(xi_−,t)<0<G(xi_+,t). C is uniformly positive there, so the left physical tail is positive and the right one negative. There are therefore three distinct sign-crossing roots. The one-change curvature cap is three counted with multiplicity, proving the full-real claim and simplicity.

## Leading coefficients and nearby entire-fiber census

Analytic inversion of b=b_c+(B/2)(xi−xi_c)²+… gives the two phase expansions. At the triple the pin motion vanishes at first order along the xi graph, so differentiating −F_b/F_t gives a′(xi_c)=M/F_t². Integrate dt/db=a on each branch to obtain Gamma. The certified orientation intervals B, t″ and the cusp intervals M, F_xixixi imply all leading coefficient enclosures by the small rational replay; alpha=t″/B. For the tangent pin slice set u=r² and xi=xi_c+r y. After removing r³, the limiting analytic equation is (−M/F_t)y+(F_xixixi/6)y³=0. Its three simple roots are 0 and ±sqrt(6/B); analytic implicit functions give the claimed order-u errors.

There are no other fold components entering this onset for all sufficiently small positive u, allowing an unquantified smaller epsilon here. The already proved whole-fiber exhaustion at b=b_c gives one multiple zero there and no others. Exterior t fences keep possible multiple pins in a fixed compact separated t interval with C>0, and the uniform physical tails then keep their phases bounded. Any hypothetical other folds for a sequence b decreasing to b_c would have a subsequence converging to the unique triple, eventually lying in the local implicit-function neighborhood with just the two certified arms. Thus, after shrinking u if necessary, the entire t-fiber has exactly these two multiple-root pins. This compactness conclusion is not asserted with the numerical 10⁻⁷ cutoff used for the explicit onset width.


Standalone replays: [tube bounds](verify_cusp_quantitative_tubes.py) and [leading constants](verify_cusp_leading_constants.py).
