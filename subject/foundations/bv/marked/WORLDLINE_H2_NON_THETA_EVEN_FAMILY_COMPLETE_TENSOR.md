# An entire non-theta H=2,T=1 four-loop graph with closed local tensor

Use a graph with hubs 0,y and these four parallel pieces: (1) the direct edge 0→y; (2) the serial pure-short (one-then-two) piece, [a,x−a], [b,y−x−b], [c,y−x−c], where b,c are increments from x; (3) a three-edge path with increments [p_1,p_2,y−p_1−p_2]; (4) another three-edge path [q_1,q_2,y−q_1−q_2]. Use that exact edge and piece order and internal/relative blocks (y,x,a,b,c,p_1,p_2,q_1,q_2), each with real orientation (Re z₁,Im z₁,Re z₂,Im z₂,u). This is a simple V=10,E=13,N=9,L=4 graph of degree sequence 2,2,2,2,2,2,2,3,4,5, hence not a theta graph. The graph label choice 0,y,x,a,b_v,c_v,p_v,p'_v,q_v,q'_v=0,1,2,3,4,5,6,7,8,9 has fixed directed edges [01,03,32,24,41,25,51,06,67,71,08,89,91]. Sorting into canonically oriented low→high edges contributes a minus (five reversals and even-degree reorder), so the signs below are specifically the physical path orientation.

In holomorphic variables define centered A=z_a−z_x/2, B=z_b−(z_y−z_x)/2, C=z_c−(z_y−z_x)/2, P_j=z_(p_j)−z_y/3, Q_j=z_(q_j)−z_y/3 for j=1,2. Indices at each holomorphic vector range over {1,2}, and ε_12=+1. The full projected degree-eight exterior tensor is:

    Λ(A_i B_l C_k P_(1,α)P_(2,β) Q_(1,γ)Q_(2,δ) z_(x,e))
       = −(2048/75) π^(49/2) ε_(i e) ε_(l k) ε_(α β) ε_(γ δ),

    Λ(A_i B_l C_k P_(1,α)P_(2,β) Q_(1,γ)Q_(2,δ) z_(y,e))
       = −(2048/105) π^(49/2) ε_(i e) ε_(l k) ε_(α β) ε_(γ δ).

All other degree-eight monomials are zero or reduce under the stated alternating projections to these values; all other Taylor degrees vanish by pure holomorphic-order locality. These are values on the displayed monomial tests, not derivative coefficients with implicit factorials. There is no graph/vertex/color factor, weighted mark claim, or diagram-to-action identification.

## Full sector and centered cubic exclusion

The three bivalent short-arm midpoint involutions force odd source power in A,B,C individually. Each is a swap of ordered increments: H=2 edge-pair wedge sign +, holomorphic-top sign +, real relative determinant sign −. Take matched widths for this symmetry (universal independence allows it). The same character holds for increment permutations of each three-edge long path. On that path the two independent centered increments transform in copies of the two-dimensional standard representation of the permutation group on three increments. There is no alternating source in degree 0 or 1. The degree-two alternating sector consists of the single two-color determinant, and its evaluation on a monomial P_(1,α)P_(2,β) picks ε_(αβ). This also follows directly from the two independent conditional anti-holomorphic contractions; the separate exact checker verifies projected degree-two rank one.

The minimum total degree is consequently three from A,B,C plus two from each long path, leaving one extra power. An extra centered short-arm variable violates the oddness in that arm. If spent as a degree-three centered source in a long path, the transfer is zero: extract the determinant of the two centered contracted vectors and v(y) in its scalar residual. Each of the two internal centered vectors must pair with a holomorphic source (the unpaired means are parallel to v(y), same-helicity centered pairings vanish, and pairing two tops repeats the same determinant direction). Thus v(y) supplies its top component, and contracting the remaining two variations gives the covariance determinant times a fixed antisymmetric degree-two differentiation of the source, evaluated at its conditional means. For a centered cubic this is linear in (s_1/S−1/3) z_y and (s_2/S−1/3) z_y. The projective within-arm shape measure after the covariance determinant is exactly uniform on the three-edge reciprocal-time simplex, so both means average to zero. The analytic beta factors are absolutely convergent here. Consequently the single extra variable can be only a hub holomorphic component or an x holomorphic component, as in the two displayed rows.

## Independent signed normalization

In a long path with ordered increments (p_1,p_2,y−p_1−p_2), the internal wedge with contracted basis entries e_1,e_2,v_top has sign + (checked by the raw exterior replay). Its transfer is therefore −4π^(11/2) (u_y/|y|) ε_(αβ), after the three negative primitive factors, two real conversions +4, and the arm shape factor π^5 Γ(1/2)/[2 Γ(5/2)^3] |y|^−1 multiplied by u_y/2. The two paths together give +16π^11 t² ε_P ε_Q, t=u_y/|y|.

For the serial one-then-two branch use the separately checked exact H2 beta transfer. Let m=3−i and κ_i=(-1)^i. Its value on z_(x,e) is

    −8κ_i π^11 ε_(l k) [
      (4/15)u_y² δ_(m,e)+(8/15)bar z_(y,m) z_(y,e)] / |y|².

On the constant x-source and the extra hub z_(y,e), it is

    −(16/3)κ_i π^11 ε_(l k) bar z_(y,m) z_(y,e) / |y|².

There is no additional sign moving the direct residual degree-two form past the even total internal anti/top degree of the other pieces. To obtain the full canonical contact use the global projective tensor formula and two-terminal Dirichlet scale separation: all of these piece masters are independently absolutely convergent. After the y Gaussian integral, its radial Γ(Σ a_i) cancels the Dirichlet denominator and leaves one half the sphere angular integral. The direct edge contributes Gamma(5/2) and the one remaining primitive minus sign and block conversion +4. Thus the precise hub factor is −2Γ(5/2)|S^4|=−4π^(5/2), not an assumption about a noncompact hub-only cutoff. Off-diagonal m≠e vanish by angular phase. The normalized sphere moments are E[t^4]=3/35 and E[t²|z_(y,m)|²/|y|²]=2/35. These give respectively +2048κ_i π^(49/2)/75 and +2048κ_i π^(49/2)/105 times δ_(m,e) and the other alternating factors. Finally κ_i δ_(m,e)=−ε_(i e). The proof is a complete signed tensor for this single ordered exterior graph; it does not assert signs for independently weighted marks.

The independent replay [exact tensor replay](worldline_h2_non_theta_even_family_tensor_replay.py) checks the graph, long-path exterior sign in the raw wedge, centered alternating quadratic rank and cubic mean-zero identities, and both angular/Gamma normalization constants exactly.

## Infinite extension: every even L≥4 in the same non-theta family

Replace the two length-three paths by p such paths, keeping the direct y edge and serial one-then-two short branch. N=5+2p, E=7+3p, L=p+2, and the mixed critical relation still holds. For p≥2 distinct high vertices have degrees p+3, p+2 and 3, so this remains non-theta. The degree 2L=4+2p wedge-sector argument is unchanged: the short branch requires three centered linear factors, each long path contributes one alternating centered quadratic, a centered cubic on any long path transfers to zero, and one extra holomorphic factor is at x or y. Use the same orientation and let the epsilon product multiply one factor from each p path.

For even p the two closed tensor coefficients replacing 2048/75 and 2048/105 are respectively

    Λ(extra x) = −[128·4^p π^((11p+27)/2)/(5(p+1)(p+3))] × epsilon product,
    Λ(extra y) = −[128·4^p π^((11p+27)/2)/((p+1)(p+3)(p+5))] × epsilon product.

The ratio is 5/(p+5). For odd p the whole tensor is zero by odd-loop top reflection; equivalently the hub angular moment is odd. For p=0 the graph degenerates to the expected two-loop theta in this particular path orientation. To check the family values, the product of the long arms is (−4π^(11/2)t)^p. For even p the two sphere moments now read E[t^(p+2)]=3/[(p+3)(p+5)] and E[t^p |z_m|²/|y|²]=6/[(p+1)(p+3)(p+5)], directly from the one-coordinate S^4 beta density. The previous serial branch and direct Ward prefactors are unchanged. The updated exact replay checked the two independent coefficients for 16 even p values and graph rank/degree counts for p=0…30. This is a closed all-even-order non-theta family, still only for the ordered exterior graph contacts.