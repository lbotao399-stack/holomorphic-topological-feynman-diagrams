# Three coincident exact colored sources: finite nonlinear Ward completion on the cylinder

Use the flat rank-two cotangent matter model on C×S¹, with three arbitrary smooth colored degree-zero primitives f_i of compact projected support, allowed to overlap completely, and one fixed neutral source χ=dt Id. Color is an ordinary Lie action commuting with the neutral scalar identity. Use distinct commuting source labels t_i and one neutral label. The cutoff order is lower heat cutoffs to zero, then upper cutoffs to infinity. All statements concern the coefficient trilinear in the three colored labels and linear in the neutral label, not arbitrary loop orders.

## Gauge path and ordered fusion coefficients

Write F=Σ_i t_i f_i, and let
A(s)=χ+exp(−sF)Q exp(sF)−Q,
interpreting the expression by its local gauge action on the internal module. The neutral source commutes with F under the graded bracket. Thus dV+V²=0 for V=ρ(A(s)), with d=[Q,·]_graded, and ∂_s V=dρ(F)+[V,ρ(F)]. The colored source coefficients are sQF, s²[QF,F]/2 and s³[[QF,F],F]/6. For distinct i,j,k define
B_ij=([Qf_i,f_j]+[Qf_j,f_i])/2,
C_123=(1/6)Σ_perm [[Qf_i,f_j],f_k].
The first bracket is symmetric in the pair labels. It can be written B_ij=[Qf_i,f_j]−Q[f_i,f_j]/2, explicitly comparing the two ordered local fusions. The triple includes both nestings for every fixed first label. They differ by
[[Qf_i,f_j],f_k]−[[Qf_i,f_k],f_j]=[Qf_i,[f_j,f_k]].
For infinitesimal source variations δ_f A=Qf+[A,f], one also has [δ_f,δ_g]A=δ_[f,g]A, directly by the derivation rule and Jacobi. These identities resolve fusion-order dependence without treating individual nested commutators as freely equal. The cyclic reassociation contributes the ordinary Jacobi relation of the even primitives. All formulas use the kinetic convention Q+ρ(A).

## Finite cutoff Ward identity

Put P=∫_(ε)^L Q*H_t dt, K=dP=H_ε−H_L, T=PV and R=(1+T)^(-1) as a formal power series. The connected wheel functional is W=κ Str log(1+T), interpreted coefficientwise. With positive cutoffs, all coefficients used here have localized smooth traces; the neutral constant vertex alone does not spoil localization of the other vertices. The Maurer–Cartan identity gives dT=(K+T)V and dR=−R(K+T)VR. With J=ρ(F) even, cyclicity and the vanishing trace of a graded Q-commutator give
(1/κ)∂_s W
=Str[(d(RP)+RP V+V RP)J]
=Str[(R(K+T)+(I−R(K+T))V RP)J].
Equivalently the multiplier inside the trace is I+R(K−I)(1+VP)^(-1). The written smooth expression avoids treating the naked I term as a separate trace-class operator. In the four-source coefficient, Str J has no such coefficient in any case. This identity retains all lower and upper heat contacts at finite cutoffs. The signs follow from RP and V both odd; moving V cyclically past RP J changes sign.

## Endpoint limits at the specified coefficient

Expand the cutoff defect only to the coefficient in question. Each term has one heat endpoint and k propagator factors, with k≤3, and compact insertion coordinates except for the unique neutral dt. The deficit is H_ε−I−H_L; pointwise convergence H_ε→I at fixed remaining positive times is not sufficient, so use the following uniform scalar trace bounds.

For k=3, simultaneous reversal of all relative displacement variables on the flat cylinder makes the product of the three derivative kernels odd. Subtract the scalar profile product evaluated at the base vertex; its relative integral is zero. The Lipschitz remainder and Gaussian convolution give C sqrt(R0) H_(cR0)(0)∏ a_j^(-1/2), R0=ε+sum a_j. As in the preceding overlap proof, the small-total-time radial majorant is s^(1/2)/(s+ε)≤s^(-1/2), s=sum a_j.

For k=2 the coefficient uses a single pair-fused colored degree-one multiplier and the neutral one-form, together with J. Here it is essential to subtract through first order. The exterior supertrace contains only the fully saturated antisymmetric product of the two contraction vectors. After freezing the profiles at the base vertex, every term has one odd holomorphic derivative and one odd circle derivative, and its relative integral vanishes under separate holomorphic or circle reversal of the homogeneous product heat kernels. The first Taylor terms vanish by simultaneous full reversal because the two-propagator contraction product is even and the linear relative increment is odd. One may use shortest periodic relative increments with odd choice off the measure-zero antipodal set; the smooth periodic Taylor remainder is bounded by a constant times the sum of squared relative distances. The Gaussian estimates dist²·H_a≤C a H_(2a), applied to the bounded-length relative paths before convolution, give the gain R0. The bound is C R0 H_(cR0)(0)(a_1 a_2)^(-1/2), whose small-time radial majorant is (s+ε)^(-1/2)≤s^(-1/2). For k≤1 the exterior supertrace vanishes identically by rank-two saturation. The elementary derivative/distance Gaussian estimates hold on the cylinder by the Euclidean image sums. These bounds justify H_ε→I inside the coefficient: no residual local multiple-overlap term remains in this completed identity.

For the large endpoint H_L, if it touches the constant neutral multiplication, compose it with the other arm at that vertex. The resulting one-derivative kernel between compact projected endpoints has large-time bound O((L+a)^(-2))+O((L+a)^(-1)e^(−c(L+a))), integrated in a with O(L^(-1)) decay. Any remaining time-integrated P edges form a compact-coordinate path and have locally integrable O(dist^(-2)) kernels in real dimension three. Otherwise H_L has compact endpoints and scalar bound O(L^(-1)), including the circle harmonic part; collapse the neutral pair into the topologically marked kernel with time weight at most its total time. That block has local O(dist^(-1)) and exponential circle-mode tail, and at most one remaining time-integrated P forms the same integrable path. These arguments also cover k=2 after dropping redundant edges. Thus H_L contributes zero. The three- and four-source coefficient traces have limits as well: at short time use the same odd subtraction for three P factors (four P factors have integrable radial power without subtraction); a two-factor trace with two unmarked one-form insertions is zero by collinearity. For large-time sectors the constant neutral reduction and the compact endpoint kernel estimates give integrability: the marked arm is locally O(dist^(-1)) and has exponential tail, and ordinary arms have O(dist^(-2)) local kernels and integrable time tails. A triangle of one dist^(-1) and two dist^(-2) factors is locally integrable in the two three-dimensional difference variables, including each individual collision.

## Completed result

Consequently the four-source coefficient of ∂_sW vanishes after both cutoffs are removed. Integrating in s or comparing its s³ coefficient gives
W_4(Qf_1,Qf_2,Qf_3,χ)+Σ_(i<j) W_3(B_ij,Qf_k,χ)+W_2(C_123,χ)=0,
with distinct-label polarized determinant normalization and k the third label. The algebraically required triple local source appears with its fixed 1/6 coefficient even though its W_2 projection vanishes in this rank-two unmarked two-vertex sector. This is a nonlinear Ward decoupling statement with coincident colored supports at this particular order, not a claim that each raw all-exact four-source wheel vanishes, or that unspecified cohomological sectors or genuine unrestricted anomalies have been settled.
