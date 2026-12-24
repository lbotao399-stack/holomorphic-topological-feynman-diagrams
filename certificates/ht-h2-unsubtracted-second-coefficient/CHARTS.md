# Scale-adaptive compact charts for the entire same-point endpoint

Consider the ordinary endpoint H=N/(U^(11/2)V^(11/2)); the positive factor 2π/1287 is omitted. Complement symmetry permits folding to m=(x+z)/2≤1/2 and multiplying by two. Below the 2 from that fold and the 2 from dx dz=2 dm dd are included. All shape scale factors removed from the stars are positive, and neither physical principal branch is changed.

## Lower chart y≤2m: exact normal desingularization

Set x=m(1+D), z=m(1−D), y=m(1+E), with D,E∈[−1,1]. Set u=D(1+E)−i(E+D²), v=−D(1−m(1+E))+i((1−m)E−mD²). Then U=m²u,V=mv. Every one of the 718 rows has bright scale degree 18, so P=N/m^18 is an exact polynomial in m,D,E. The independent order-ten normal identity for N (at every fixed m>0) implies that P contains no terms of total D,E degree below ten, identically in m. There is no loss of any longitudinal powers in using this identity.

Partition the square into four max-norm sectors, with (D,E)=(±r,rj) or (rj,±r), r∈[0,1], j∈[−1,1]. Use u=r u*, v=r v*, P=r¹⁰ P*. The full pulled measure on each chart is exactly
4 m^(7/2) P*(m,r,j)/[u*^(11/2)v*^(11/2)] dm dr dj.
The r^-1 loss disappears exactly, including the radial area factor r. Thus near r=0 one integrates a bounded polynomial-root density, not an envelope proportional to r^-1 in the flattened variables. For 0≤r≤1/2, |u*|≥1/2 and |v*|≥1/4: in D-dominant sectors take real parts, and in E-dominant sectors take imaginary parts and use D²/r≤r. On the two D-dominant sectors the only interior principal split is j=−r (D<0, bright) or j=mr/(1−m) (D>0, dark). On the other two sectors there is no interior cut, by the strict inequalities at r<1 away from their rims.

There are only two types of boundary rim in the lower chart. The bright normalized star vanishes at |D|=1,E=−1. With p=1−|D|, q=1+E≤1/4 and p≤1/4, |u|≥(p+q)/4 and |v|≥3/8 by their real/imaginary equations. The numerator has an exact bright row margin min(i+j+p_star,j+k+p_star)≥5; in these rim coordinates the small coordinate factors and |u| are O(p+q), so |P|≤M'(p+q)^5 for an explicit finite row majorant. The absolute density has only a codimension-two (p+q)^−1/2 tail, O(δ^(3/2)) for p+q≤δ, uniformly in m down to zero. The dark normalized star can vanish only at m=1/2, |D|=1,E=1. Put s=1−2m, p=1−|D|, q=1−E, all ≤1/4. The real part gives |v|≥(9/32)(s+q); the imaginary formula gives m p≤|v|+q, hence |v|≥(s+p+q)/16. Also |u|≥3/4 there. The reflected dark row margin min(l+m_exp+q_star,m_exp+n+q_star)≥5 controls the numerator by (s+p+q)^5. This is a codimension-three tail O(δ^(5/2)). These estimates do not use any small longitudinal σ; their constants are from normalized bounded factors. For example a safe common row majorant before the fixed geometric star constants is 12^28·Σ|row coefficient| (the complements, normalized stars and small-factor quotient bounds per unit power are below 12 on the indicated collars).

## Upper chart y≥2m: exact positive-scale extraction and no cuts

Set y=w, m=wℓ, w∈[0,1], ℓ∈[0,1/2], and preserve D=d/m. Then
U=w²ℓ [D+i(ℓ(1−D²)−1)], V=w [−ℓ D(1−w)+i(1−ℓ−wℓ+wℓ²(1−D²))].
Call the bracketed factors u~,v~. Every row of N has exact w-degree at least 18 and ℓ-degree at least six; more precisely the explicitly scaled factors give w^18 ℓ^β, β=i+k+p_star≥6. Thus define an exact polynomial P~=N/(w^18ℓ^6) and the entire upper pulled measure is
4w^(7/2)ℓ^(3/2) P~(w,ℓ,D)/[u~^(11/2)v~^(11/2)] dw dℓ dD.
The bright imaginary part is ≤−1/2 and the dark imaginary part is strictly positive in the interior. No principal cut breaks any open chart. The only possible dark zero is w=1,ℓ=1/2,|D|=1. Put s=1−w,t=1/2−ℓ,p=1−|D|. On their 1/4 collar the dark imaginary part is ≥2t+s/4+p/32. The same reflected margin bounds P~ by a fixed row majorant times (s+t+p)^5, and this again gives O(δ^(5/2)) in three rim variables. The half powers of m,w,ℓ can be removed by square substitutions (e.g. m=t²/2, w=v², ℓ=h²/2), with polynomial Jacobians.

## Consequence and scope

The entire integral is now a small set of compact branch charts with exact cancellations of normal and longitudinal factors, only three types of weak boundary rims, and cut splits explicit before interval evaluation. Lower-chart rational cut graphs can be converted to rectangular charts by affine rescaling of j on each side. No global proof needs brute forcing a compact original-coordinate mesh down to normal width τ or paying σ^-28 face constants. The majorants here are conservative at the small rims; a usable whole bound still needs directed range accumulation of the reduced polynomials P* and P~ on the compact interiors. This is not yet a whole integral enclosure or proof that F_end+B survives.

Replay takes the canonical 718-row TSV (SHA256 127f3040159928c3282bc58cceb90adc32d4c6714174b0353e5f2a26b3674de1) and hard-checks the complete row scales, both physical star formulas, the two lower cut equations, and exact scale exponents. It does not replace the independent order-ten normal cancellation replay.