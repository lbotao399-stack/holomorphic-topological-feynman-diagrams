# Actual distant cusp onset in fixed physical q fibers

For the already certified actual distant triple (b_c,t_c,ξ_c), define q=(1+1/b)t/(1+t), z=1/b, and q_c=q(b_c,t_c). Its exact enclosure gives `.58525695<q_c<.58525698`. The discriminant cusp opens strictly toward **q<q_c**: both neighboring real fold arcs have a strict quadratic q maximum at the cusp. For every 0<δ=q_c−q≤9×10⁻⁹, both actual distant fold pins exist inside the known quantitative cusp tube. At fixed q and increasing z the maximum fold occurs first, then the minimum. Every physical pin between them gives exactly **three simple real roots**, all in the true phase profile, as follows from the existing nonasymptotic b-t cusp chamber proof. The literal interval does not claim absence of all other distant or old-component folds outside the local tube.

## Transverse coefficients

Use the verified b-coordinate expansions as u=b−b_c>0:
`t_±=t_c+a u±Γ u^(3/2)+O(u²), ξ_±=ξ_c±L√u+O(u)`,
where minus means the minimum, plus the maximum, a=t″/b″ is strictly negative, Γ>0, L=√(2/b″)>0. Take q_b and q_t at the actual cusp, and put
`D=−(q_b+a q_t)>0`.
Indeed q_b=−t/[b²(1+t)]<0 and q_t=(1+1/b)/(1+t)²>0. Then
`q_±(u)=q_c−D u±q_t Γ u^(3/2)+O(u²)`.
At fixed positive δ invert:
`u_±(δ)=δ/D±q_t Γ δ^(3/2)/D^(5/2)+O(δ²)`.
The central z and phase positions are
`z_±(δ)=z_c−δ/(b_c²D)∓ q_t Γ δ^(3/2)/(b_c² D^(5/2))+O(δ²)`,
`ξ_±(δ)=ξ_c±L√(δ/D)+O(δ)`.
The exact rational interval replay gives the leading full z separation coefficient in (.676,.684), with the smaller z on the positive-phase-offset maximum branch. The full t separation coefficient is in (.701,.709), using the derivative `−q_c/(1+z_c−q_c)^2` of t at fixed q. The leading half phase separation coefficient L/√D lies in (4.355,4.366). These expansions are physical coordinates, not an arbitrary reparameterization of root count.

At the cusp viewed on the analytic F=F_ξ=0 phase graph, q′(ξ_c)=0 and `q″(ξ_c)=−D b″(ξ_c)<0`. This supplies a strict local maximum of q on both sides of the ordinary cusp and orients the phase chart independently of a drawn diagram.

## Literal, nonasymptotic fixed-q slice

The prior exact b-t tube contains both folds for 0<u≤10⁻⁷, with full t-width between `.0382 u^(3/2)` and `.0558 u^(3/2)`. The entire tube has a∈(−.124,−.121): use the exact central a bracket and its bounded phase derivative on the known phase tube. Thus the rational kinematics from the cusp and pin radius boxes give `.099<−dq/db<.104` separately on both actual arcs. By integrating to u=10⁻⁷ both arcs cover every δ up to 9×10⁻⁹. At the same b, the maximum t and q exceed the minimum t and q. The mean value theorem in q at fixed b, followed by its monotone b derivative and then the exact coordinate z=1/b, gives the nonasymptotic bounds
`.5 δ^(3/2)< z_minimum(δ)−z_maximum(δ)< 1·δ^(3/2)`.
Both positive constants have buffered rational replay margins.

At fixed q, t increases with b, while the two local t fold graphs decrease with b. Between the two inverse b crossings the pin therefore lies strictly between the corresponding t fold endpoints of the existing physical cusp chamber, which proves the actual three-root assertion. For a sufficiently small neighborhood of the cusp the neighboring exterior chamber has one simple root, by the previously proved all-phase cusp properness, no exterior real root at the triple, and local analytic cusp unfolding. No explicit numerical no-other-fold cutoff outside the displayed between-fold region is asserted here.

Portable arithmetic-only author replay EXIT0. It uses the pinned physical cusp enclosure and prior exact onset/continuation constants rather than reconstructing the full angular source in this coordinate-only check.
