# Equator pairing and a two-loop position amplitude

Audit base: a2a2f09724735498075b8050a9ec0b02d33f87c7.

## The deficit-one equator/plane identity (D3)

In type (H,T)=(1,1), take a connected oriented graph of deficit one with distinguished external vertices a and r, with r at the origin. Use the closed edge form and normalized Gaussian measure from NONLAMAN.md. For a=(z,\bar z,u), set u=0 and absorb e^{λ_a z} into the fixed-position form. Write V=dt_0∧...∧dt_{N-1}, E_t=∑ t_e∂_{t_e}, and Ω_0=i_{E_t}V. The fixed-position form has degree N and on the plane is β=fV+η∧d\bar z, with η of time-form degree N−1.

The complexified vector 2E_t+2∑_v \bar z_v∂_{\bar z_v}+∑_v u_v∂_{u_v} contracts each holomorphic and real edge factor to zero, since their Euler coefficients are 1 and 1/2. The holomorphic coordinates and dz_v are fixed. In fibre integration, the vertical contraction cannot contribute to the top fibre coefficient because it lowers fibre degree and there is no term of fibre degree higher than the fibre dimension. Consequently i_{2E_t+2\bar z∂_{\bar z}}β=0. Its component with no d\bar z gives η=(−1)^N(f/\bar z)Ω_0. This is a Gaussian coefficient identity and does not require a change of complex contour; the polynomial part of f is divisible by \bar z. In the plane pushforward, place d\bar z_a first among the holomorphic differentials. Moving it past the old fibre has even parity, since there are 2(|V(Γ)|−2) old fibre differentials. Moving it across the N−1 time factors gives (−1)^{N−1}. Thus the plane coefficient of Ω_0 is −∫_C (f/\bar z)d²z/π.

Expand f coefficientwise in formal sources as ∑_{a,c} c_{ac}(t) z^c \bar z^a exp(−S(t)|z|²), where S>0 is the two-terminal Schur complement. The scaling c_{ac}(ρt)=ρ^{−N−a}c_{ac}(t) follows because the holomorphic and real determinant prefactors scale respectively as ρ^{−(n+1)} and ρ^{−(n+1)/2}, the real Wick block at u=0 gives ρ^{−(n+1)/2}, every fixed \bar z in a holomorphic mean contributes ρ^{−1}, and N=2(n+1). The effective holomorphic source factor is scale invariant. At even n the real block has odd dimension n+1 and only Wick pairings at u=0, so both densities are identically zero.

The contour integral ∮_{|z|=1} dz z^c\bar z^a retains c=a−1 with factor 2πi. For these monomials the radial Schwinger integral t=ρs supplies Γ(a)S(s)^{−a}. The angular Gaussian integral of z^c\bar z^{a−1} on the plane retains exactly the same monomials and supplies Γ(a)S(s)^{−a} with measure d²z/π. Thus the equator pairing equals −2πi times the plane projective integral coefficientwise; the densities already agree up to that factor prior to projective integration. This proves D3 whenever the corresponding limits converge and with identical compact projective cutoffs before a limit. It does not claim matching arbitrary finite heat cutoffs, nonzero topological momentum, or a pairing with the unmodified bulk form. The known paw benchmark checks the sign and normalization: −πλ_1/8 on the plane and +iπ²λ_1/4 on the equator.

## Exact nonzero two-loop position benchmark

Take m parallel two-edge paths (K_{2,m}), with the two endpoints a,r fixed, all middle vertices integrated, and oriented edge order (a,1),(1,r),...,(a,m),(m,r). This graph has deficit one and n=m−1 loops. Write R=(z\bar z+u²)^{1/2}>0. For one path, direct expansion of the edge wedge in order (d\bar Z,dU,dt_0,dt_1) gives (\bar z U−u\bar Z)/(2t_0t_1) before Gaussian integration. Write T=t_0+t_1. The Gaussian means are U=t_1u/T and \bar Z=t_1\bar z/T+λt_0t_1/T, with prefactor T^{−3/2} exp(−R²/T+λ z t_1/T) after multiplying the edge normalization. Thus the scalar time density is −λu T^{−5/2} exp(−R²/T+λ z t_1/T)/2. Change to s=t_1/T with Jacobian T and use ∫_0^∞ T^{−3/2} exp(−R²/T)dT=√π/R. It gives exactly A_path(λ)=−(√π/2)(u/R)(e^{λz}−1)/z, with entire extension at z=0. This independently proves the path formula at all source orders.

The only sign in multiplying m copies is (−1)^{m(m−1)/2}, since passing from (d\bar Z_j,dU_j) by blocks to all holomorphic followed by all real internal differentials gives that number of transpositions; every residual path time block has even degree. Absolute time integrability holds for R>0 because exp(λ z s) is bounded on 0≤s≤1. In particular

A_{K_{2,3}} = (π^{3/2}/8)(u/R)^3 ∏_{j=1}^3 (e^{λ_j z}−1)/z,
[λ_1λ_2λ_3] A_{K_{2,3}} = π^{3/2}u³/(8R³).

The m=2 specialization agrees with C4_opp. Independent integer Bareiss determinant tests reconstructed the coefficient in the specified edge/fibre order for m=1,...,7, twelve inputs per m: 84/84 agree, 45 nonzero controls reject omitting the orientation sign. This is a reducible two-loop amplitude and does not evaluate all five-vertex topologies or other endpoint choices.

## Replay

Run `node subject/foundations/nonlaman/check_equator.js` from the repository root. The script checks the block-orientation signs, the angular coefficient selection, and two separate beta-integral controls. These finite checks complement the analytic proof above.
