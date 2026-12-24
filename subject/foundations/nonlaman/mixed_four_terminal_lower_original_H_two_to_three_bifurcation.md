# Explicit lower-pin bifurcation: two persistent H roots and a third entering from infinity

Use the actual separated middle matched source H with b=b_original/a and t=b_original/c_original. Throughout the explicit box
13999999/10^7 ≤ b ≤ 1400001/10^6,   0<t≤10^(-6),
there are exactly **two** simple real H zeros if C≤0, and exactly **three** simple real H zeros if C>0. For every fixed b∈[13999999/10^7,7/5), this gives a rigorous finite-pin transition at t=t_l(b), the already classified lower constant-channel crossing. The two finite roots persist analytically through the transition, while a third enters from negative infinite phase as t increases. There is no finite double root in this box. No extrapolation to other fixed b lines is intended.

## Exact count on both sides and a finite crossing inside the box

Both finite-rectangle sign checkers from the previous three-root sector extend to the enlarged left endpoint b=13999999/10^7. They prove Z>0 up to x=.1 and ρ<0 from x=.1 to 1 by the same exact cusp-weighted perturb bound (error <281×10^-6; cusp negative margin >832×10^-6). Thus if C≤0 the density is strictly negative everywhere, and if C>0 it has exactly one sign change. The separate actual phase replay gives H_scaled(−4)<−.025 and H_scaled(6)>20 throughout this enlarged finite box, with interval outputs about (−.02603573,−.02592540) and (20.22895,20.23242). Right phase tail is negative at every finite pin. Left phase tail is negative for C<0, also negative at C=0 because the next Watson coefficient is strictly negative, and positive for C>0.

If C≤0, strict G''<0 for G=e^(−ξ)H gives at most two total real root multiplicities. The two phase intervals (−4,6) and (6,+∞) force both roots; they are simple. If C>0, exactly one density sign change gives at most one real G'' zero with multiplicity, hence at most three H zeros, and the extra sign interval (−∞,−4) forces the third. All three are simple. These counts use the full real line, not just a finite sampling window.

The lower curve t_l strictly decreases to zero at b=7/5 by the previous exact monotonicity proof. At the left b endpoint its exact interval is
177641053/268435456000000 < t_l < 88820527/134217728000000,
approximately (6.61764491349×10^(-7),6.61764495075×10^(-7)).
Therefore every indicated b<7/5 has its simple lower C crossing strictly inside this finite t box. The bracket replay compares exact tilted positive series enclosures to the rational sign rule, then bisects with rational arithmetic; no phase-quadrature inference is used. The classified sign is C<0 below t_l, C=0 there, and C>0 above. At b≥7/5 every finite pin of this box has C>0.

## Escape law and local continuation

The two finite roots at the crossing are simple, so both continue analytically in t through t_l by the implicit function theorem (analyticity of the exact source in ξ and separated pins). The third root above t_l lies left of −4; as t↓t_l it must escape to −∞, since otherwise a bounded subsequence would give an additional finite root at the crossing by continuity. The same argument holds uniformly in approaching the corner (7/5,0) from the upper side of the lower crossing, because the cusp at that corner has only the two finite simple roots and strict negative sign in the far-left phase. Equivalently, in the negative-tail coordinate y=|ξ|^(-1/2) the normalized physical amplitude is s mathcalH=C−K y+O(y³), K>0, with uniform differentiated expansion making it strictly decreasing for all sufficiently small y. The escaping root is precisely the local zero of this endpoint expression when C>0.

At a fixed b<7/5 in the box, set δ=t−t_l(b)>0 and let C_t(b,t_l)>0 be computed in the same positive source normalization as K. Then
δ² |ξ_escape| → [K(b,t_l)/C_t(b,t_l)]².
This follows from the simple constant crossing C=C_t δ+O(δ²) and the tail zero equation C=K y+O(y³). In the joint limit b→7/5 from below with δ→0, the coefficients approach the exact cornerstone values
C_b=9/8,   C_t=17/100,   K=49/(75√π)
in mathcalH=E_arc∫ e^(ξxv)Σ U_j√L [2ξv/(1+b)]^j dv. Hence δ²|ξ_escape|→38416/(2601π). The same corner escape law uses δ=t at b=7/5. The first two coefficients follow by differentiating the exact A+B m row at (7/5,0), where m(0)=1/2 and m_q(0)=1/16; the K value follows from the exact endpoint Watson coefficient. The replay checks both derivatives and the rational part of the escape constant with no numerical substitution.

The bifurcation is at infinite phase, not a finite saddle-node, and no direct coincident h geometry or other source branches are classified here.
