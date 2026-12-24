# Six-terminal zero-cycle height tree: exact spectral density and a non-CY4 cover

## Signed channel and Euclidean integral

Take fixed distinct x,y,r,t,v on the unit holomorphic circle at real height zero and s at holomorphic zero and real height H. The graph has two direct edges x–A,y–A and four length-two outward paths A–B_P–P (P=r,t,v,s). It has 10 edges, 11 vertices, and zero graph cycles. At precisely one antiholomorphic source per path internal vertex, each path determinant contracts to −(u_A−H_P)/(2τ_P), and the direct angular determinant to −(xbar−ybar)u_A/2, as in the earlier [zero-cycle four-terminal tree](physical_height_tree_so7/README.md) and [five-terminal tree](FIVE_TERMINAL_HEIGHT_CUT_NONVANISHING.md). Their product, up to the fixed global fibre orientation sign, is −(xbar−ybar)/32 times the four width factors times u_A^4(u_A−H). The sign is irrelevant for nonvanishing and is stripped below. Since x,y are distinct and H≠0, the physical prefactor is nonzero. Each path inner width ratio has unit integral at this source order. The total gamma shape is 3/2+3/2+4/2=5; the central mixed Gaussian takes away 3/2, hence radial prepower ρ^(5/2).

Writing η for the height-pin conductance fraction, the real Wick variance is 1/(2ρ), mean ηH. The Wick result is
3H(5η−1)/(4ρ²) + H³(10η³−6η²)/(2ρ) + H⁵η⁴(η−1).
The radial moments yield Γ(3/2), Γ(5/2), Γ(7/2). Let ℓ=1/(1+H²), normalize the five unmoved shares t_i by 1−η and let W=√(t_x t_y/(t_r t_t t_v)). Let q=Σ_{i<j}|z_i−z_j|²t_i t_j, with measure W dt on the simplex. Strip the fixed source and Gaussian orientation constant, Hℓ^(3/2), and 3√π/8. The resulting real Euclidean channel is J(ℓ)=∫W J_q(ℓ)dt with
J_q(ℓ)=∫₀∞ [(h+ℓ)^−3/2 f₁+(1−ℓ)(h+ℓ)^−5/2 f₂+5(1−ℓ)²(h+ℓ)^−7/2 f₃]dh,
where h=η/[(1−η)q],
f₁=h^−1/2 q^−1(4hq−1)(1+hq)^−3,
f₂=h^−1/2 q^−2(4(hq)³−6(hq)²)(1+hq)^−3,
f₃=−h^−1/2 q^−3(hq)⁴(1+hq)^−3.
For example, the fixed-η Dirichlet Jacobian is η^−1/2(1−η)^(7/2), and the quadratic denominator is ℓ(1−η)²q+η(1−η). Combining this with the three Wick polynomials gives the same power (1+hq)^−3 in all channels. The distinct-pins assumption implies q>0 except at simplex vertices, where q is comparable to the sum of small shares. At the worst such vertex W has radial degree −1 with integrable angular powers; dimension four then implies ∫W/q and ∫W|log q| finite.

## Exact negative-axis cut

Put e=ℓq, k=1−e, L=1−ℓ. Substitute h=ℓ z²/(1−z²) and u=z²:
J_q(ℓ)= (2/e)∫₀¹ P(z²)/(1−kz²)^3 dz,
P(u)=(1−u)^2[(4e+1)u−1]+L(1−u)[4e²u³−6eu²(1−u)]−5L²e²(1−u)u⁴.
This rational reduction is on the real Euclidean interval and fixes the germ. Divide P in powers of d=1−ku. Write a₃=P(1/k), a₂=−P′(1/k)/k, a₁=P″(1/k)/(2k²); these multiply d^−3,d^−2,d^−1, respectively. Integration of d^−2 has coefficient 1/2 of K(e)=atanh(√(1−e))/√(1−e); integration of d^−3 has coefficient 3/8, by integration by parts. Thus
R(ℓ,q)=(2/e)(a₁+a₂/2+3a₃/8), and J_q=R K(e)+a rational expression.
This determines the cut at ℓ=−σ<0 without a beta sign ambiguity: K(e)=∫₀∞ [2√(1+y)(y+e)]^−1dy has upper-minus-lower jump −2πi/(2√(1−e)). Consequently Disc J(−σ)=−2πi C(σ) with
C(σ)=∫ W R(−σ,q)/(2√(1+σ q)) dt.
The rational pieces have possible poles only e=0,1 and hence no jump for σ>0,q>0. On compact negative-parameter intervals the q→0 growth is at most q^−1 plus |log q|: a₃=O(e²), a₂=O(e), with the explicit rational d^−2 and d^−3 endpoint terms scaling at most e^−1,e^−2 respectively before the common 2/e. This dominates lateral limits and justifies passing the difference through dt. Local analytic coefficient cancellation gives a₁=e(7−6L)+O(e²), a₂=O(e²), a₃=O(e³) or equivalently the combined coefficient e(7−6L)+O(e²). The combined identity alone suffices and follows by expanding P in d: ∂_e(P/(1−ku)^3) at e=0 is [7u−6Lu²]/(1−u). Therefore R=2(7−6L)+O(e), and C(0^+)=∫W=Γ(3/2)²Γ(1/2)³/Γ(9/2)=4π²/105. The order-zero jump is nonzero. Equivalently the real germ has −2 ∫W/q /ℓ + (4π²/105)log(1/ℓ)+O(1). Physical Hℓ^(3/2)=±ℓ√(1−ℓ) is an algebraic prefactor and leaves a nonzero ordinary cut, starting one order higher. The zero-height H=0 coefficient vanishes, without contradicting this statement.

## Natural cut cover and obstruction to the square mechanism

Set S=Σt_i and A_±=Σ z_i^{±1}t_i in homogeneous P⁴. The radical in the spectral integral is, up to rational multiplier, 1/√[(∏t_i)D/S⁷], D=(1+σ)S²−σ A_+A_−. Its square class is that of (∏t_i)S D. The six hyperplanes and the rank-three quadric form a reduced branch divisor of degree 8 for σ>0 (the quadric is irreducible and is not a plane). The normal double cover therefore has dualizing line bundle π*O_P⁴(−1). Using π_*O=O⊕O(−4), its H⁰ of the dualizing line bundle vanishes. On any smooth projective resolution an algebraic top form restricts on the smooth locus of the cover and, by normality and invertibility of the dualizing line bundle, extends as a section across codimension at least two. Hence its h^{4,0} is also zero. This rules out the five-terminal square method of using the same cover's holomorphic top form to detect a compact CY-type constituent. It does not rule out nontrivial compact H⁴ of other weights/Hodge types, nor a different period realization, and does not give a rank assertion.

## Explicit multiplier and first spectral jet

In d=1−ku the polynomial becomes (d−e)²[5e−(4e+1)d]/k³ + Le(d−e)(1−d)²[10e−(4e+6)d]/k⁴ −5L²e²(d−e)(1−d)^4/k⁵. Reading d²,d¹,d⁰ then gives exactly
R=(14+5e−e²/4)/k³ − L(12+56e+39e²/2)/k⁴ + L²e(35+175e/4)/k⁵.
In particular a₂=O(e²), a₃=O(e³), and R(0,q)=14−12=2 directly. The derivative in ℓ at zero is 12−22q. Thus C(σ)=∫W [1+σ(21q/2−6)]dt+O(σ²), with uniform remainder since 0≤q≤1. For the Euler tails the sharper a₂,a₃ orders just given imply rational endpoint growth at most 1/e. The local physical square root is chosen by continuation from 0<ℓ<1, not by an independently prescribed slit.


## Positive spectral tail and an exact two-sign-change example

Use the normalized signed tree density C(σ) defined above. Let α_x=α_y=3/2 and α_r=α_t=α_v=1/2. The unnormalized measure is W dt=∏t_i^(α_i−1)dt. For any distinct unit-circle pins Q vanishes only at the five coordinate vertices. Let L_ij=|z_i−z_j|². Near vertex i write t_j=r ξ_j/L_ij (j≠i), Σ ξ_j=1, with r=Σ_{j≠i}L_ij t_j. Then Q=r+r²g_i(ξ) with g_i polynomial on the compact angular simplex. Uniformly in ξ, the positive real inverse satisfying Q=q has r=q+O(q²) and ∂r/∂q=1+O(q), by elementary inversion near zero. The W-weight is r^(β_i−1) times an angular Dirichlet density and a smooth factor 1+O(r), uniformly, where β_i=Σ_{j≠i}α_j. Its pushforward thus contributes q^(β_i−1)(A_i+O(q)) and
A_i=[∏_{j≠i}Γ(α_j)L_ij^−α_j]/Γ(β_i).
Only the two direct vertices have β_i=3; all others have β_i=4. Therefore the Q-density at zero is ρ(q)=A q²+O(q³), A=A_x+A_y>0, with explicit A_i=(π²/4)∏_{j≠i}L_ij^−α_j for i=x,y. No regularity of the Q-density away from zero is needed.

Write f_σ(q)=R(−σ,q)/(2√(1+σq)) and t=σq. The exact three summands of f_σ(t/σ) have denominators 2(1+t)^{7/2}, 2(1+t)^{9/2}, 2(1+t)^{11/2}, respectively. Their numerators are polynomials of degree at most two in t multiplied respectively by 1, 1+σ, and (1+σ)². So for σ≥1 and 0≤t≤σ,
σ^−2 |f_σ(t/σ)| ≤ K(1+t)^−7/2,
using σ^−1≤2/(1+t) and (1+σ)/σ≤2. Pointwise,
σ^−2 f_σ(t/σ) → t(175t/4−35)/[2(1+t)^(11/2)].
The portion q≥δ>0 contributes O(σ^−3/2) to C, because the same bound gives |f_σ(q)|≤Kσ^−3/2 q^−7/2. On q<δ, σ C(σ) has integrand σ²ρ(t/σ) · σ^−2 f_σ(t/σ), bounded by K′t²(1+t)^−7/2, which is integrable. Dominated convergence yields
lim_{σ→∞} σ C(σ) = A[ (175/4)B(5,1/2)−35B(4,3/2)]/2 = 16A.
Here B(5,1/2)=8B(4,3/2) and B(4,3/2)=32/315. Thus C(σ)>0 for all sufficiently large σ as well as for sufficiently small positive σ. This does not decide the intermediate sign.

For a regular pentagon, the adjacent and diagonal squared chords a,b=(5∓√5)/2 satisfy ab=5. At each direct pin the product of all four L_ij^−1/2 is 1/(ab)=1/5, with one additional L_xy^−1 for the other direct pin, hence A=π²/(10L_xy). This gives the exact geometric distinction lim σ C(σ)=8π²/(5L_xy) for adjacent versus diagonal attachments of the two direct edges. Also E[Q]=(65+4L_xy)/99 under the normalized W measure: the Dirichlet formula is E|Σ t_i z_i|²=(α₀+|Σ α_i z_i|²)/(α₀(α₀+1)), α₀=9/2, and Σ α_i z_i=z_x+z_y for the regular pentagon. This gives C′(0)/C(0)=21(65+4L_xy)/198−6 (the common C(0)=4π²/105). No input relies on a conjectural differential rank.


## Exact intermediate negativity and at least two sign changes

Use z_j=(1+i j/100)/(1−i j/100), j=0,…,4, with the first two pins direct. All five are distinct. For real p,q the rational unit-circle parameterization has squared chord 4(p−q)²/[(1+p²)(1+q²)], so every chord is ≤4(4/100)²<1/100. Hence 0≤Q≤1/100 on the whole simplex (indeed Σ_{i<j}t_it_j≤1/2). Evaluate the exact multiplier at σ=1, so e=−Q, L=2, k=1+Q. The first summand of R is at most 14, the second at most −2(12−56/100)/(101/100)^4<−21, and the third is nonpositive since e≤0 and 35+175e/4>0. Thus R<−7, and the analytic positive W measure implies C(1)<0. The density is real analytic on σ>0 by compact simplex integration with uniform local denominator bounds. Since C(0)>0 and C is positive for all sufficiently large σ by the tail theorem, it has at least one sign-changing zero in (0,1) and at least one in (1,∞). No claim of uniqueness in either interval.
