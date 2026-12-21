# Remaining double-tip-bridge p² contact: exact two-dimensional rational/log master

Use the previously fixed four-loop graph orientation, q=x−w, p=(x+w−y)/2, and centered added-arm coordinates A,B. The remaining independent tensor component Λ(AB z_p²) is characterized by the exact master below. It is a compact two-dimensional integral of rational functions and a single explicit log r; no evaluated primitive-period class is claimed. The already established components remain Λ(ABz_y²)=−4iπ^(19/2)(3π²−20)/315, Λ(ABz_q²)=−4iπ^(19/2)/21 and Λ[AB(A²+B²)]=Λ(ABz_q²)/2.

## Covariance before angular/time reduction

After the added-arm contractions the core diamond is decorated by (u_q/|q|)². Before the Gaussian q tilt the two tip position variables have scalar independent variances α,β and means λy,μy, with δ=λ−μ. As before set D=1+2t(α+β), κ=δ/D, σ=(α+β)/D, and c=2tαβ/D. Define
     
    γ=(λ+μ−1)/2−t(α−β)κ,
    A_q=α/D, B_q=−β/D,
    A_p=α/2−tα(α−β)/D, B_p=β/2+tβ(α−β)/D.
     
Here q and p have means κy and γy, and A_q,B_q and A_p,B_p are their respective covariances with x and w. They follow from the rank-one update by exp(−t|q|²). With ℓ(v)=(u_y bar z_v−bar z_y u_v)/2, apply Gaussian integration by parts to f=u_q² z_p². Since E[u_q z_p]=κγu_y z_y (mixed real-top/hol covariance zero by isotropy), the normalized angular Wick bracket, after extracting αβ/D² and the same 2/15 mean as in the y² and q² cases, is
     
    γ²[D−3+(2/7)tD κ²] −4t(α−β)κγ
        +[D²/4−t²(α−β)²](3κ²+5σ).
     
For example the directional mixed derivative has coefficient 4(ℓ·u)(ℓ·z)=−2u_y bar z_y; the angular factors for the p-p derivative are 2E[u_y⁴]/(2/15)=3 and 2E[u_y²]/(2/15)=5. This verifies the unlike-variable covariance terms, which would be missed by copying the q² bracket.

The potentially conditional single-tip tail is handled exactly as in the q² audit: at fixed other tip and hub subtract the degree-zero endpoint contribution on a radial larger-tip shell before interchanging. The leading p test in that tip is z_tip²/4; the other angular factor is phase-neutral, and one opposite ℓ charge is insufficient to saturate it. Thus this subtraction is zero at each Gaussian time tuple and gains one power of the large radius in the remainder. Conormal Gaussian time estimates justify absolute Fubini on the subtracted terms; comparable large tips have ordinary absolute integrability by both extracted determinant gains. The corresponding differentiated cutoff terms vanish by the same phase projection. Hence the following signed integrals are for the canonical compact Ward limit, not unprojected conditionally convergent moments.

## Exact compact master

Use r,z∈(0,1) and notation
     
    a=r², D_z=(1−z)^−1, b=z r²/(1−r²),
    f=(1+r²)/(1−r²), g=2r/(1−r²),
    c₁=(1+zrg)/2, c₂=r(1+zf)/2 .
     
The letters here are local to this master (D_z is the same tilt factor D in the compact parameterization). Define the explicit shape integrals
     
    I₀ = π(1−r)(1+r²)/[2(1+r)³],
    I₁ = −πr(1−r)/(1+r)³,
    I₃ = −(π/2)log r,
    I₂ = I₃−π(1−r)(r²+4r+1)/[2(1+r)³],
     
and combine them as
     
    U=c₁² I₀+2c₁c₂ I₁+c₂² I₂,
    V=−g r c₁ I₀−r(f c₁+g c₂)I₁−f r c₂ I₂,
    W=g² I₀+2fg I₁+f² I₂,
    Z=I₃−z² W.
     
Then with the same signed prefactor as the q² calculation,
     
    Λ(AB z_p²)= +i(4π^(17/2)/15)·J_p,
     
    J_p = 2∫₀¹ dr∫₀¹ dz (1−z)^(3/2)
       { [ (D_z−3)U −2zV +(3/4)r²Z ] / [(1−r²)(1+b)²]
         +(4/7)b U / [(1−r²)(1+b)³]
         + 5D_z Z / [8(1+b)] } .
     
The displayed terms with I₀,I₁,I₂ within their respective combinations should be kept together near r=1: their direct defining moment integrals give stable absolute majorants despite apparent rational poles. Equivalently substitute z=1−s²; all remaining coefficient functions are rational in r,s and linear in log r, integrated on the unit square. This is a genuinely explicit rational/log master with no remaining shape integrals, although the reduction does not establish whether its value exhausts Q+Qπ².

## Shape calculation and convergence check

Let inverse heat scale s₀ with X=s₀v,Y=s₀(1−v), t=s₀τ. Write K=l/v+m/(1−v), l=λ(1−λ), m=μ(1−μ), and compact z=τK/(1+τK). Then σ=K/(2s₀D_z) and ξ=(α−β)/(α+β)=(l/v−m/(1−v))/K. At fixed shape, γ=(λ+μ−1)/2−ξ zδ/2, and the preceding Wick bracket becomes
     
    γ²[D_z−3+(2/7)s₀b] −2ξ zδγ
        +(1−z²ξ²)(3δ²/4 +5KD_z/(8s₀)).
     
The common radial Laplace integral is s₀ e^(−s₀(1+b))ds₀. The pre-shape measure is √[v(1−v)]/M times (1−z)^(3/2), M=(1−v)l+vm. For the term with K=M/[v(1−v)] that factor cancels to 1/√[v(1−v)]. Without K, it remains √[v(1−v)]/M. This gives the two different shape multipliers in J_p.

Take ν=(1−v)λ+vμ, n=1−2ν, Nν=ν(1−ν), η=1−2v, ω=√[v(1−v)], and choose δ≥0 (the other branch supplies factor 2). Then δ=r√Nν/ω and M=Nν(1−r²). Algebra gives
     
    ξ=fη+g nω/√Nν,
    γ=−c₁ n−c₂ η√Nν/ω .
     
Without K the transformed measure is dνdv/[√Nν(1−r²)]; with K it is √Nν/ω² dνdv. The four integrals I₀,I₁,I₂,I₃ are, respectively, the following moments with plain dνdv on the allowed domain: n²/√Nν, nη/ω, η²√Nν/ω², and √Nν/ω². Thus U,V,W are precisely the needed γ², ξδγ and ξ² moment contractions, and δ² contributes r²I₃. This verifies the full formula including the two appearances of Z.

For explicit integrations, at fixed r,ν the v limits are
     
    v_−=r²(1−ν)/[ν+r²(1−ν)], 
    v_+=(1−ν)/[(1−ν)+r²ν].
     
Their logit interval length is −4log r, proving I₃. Also η²=1−4ω² implies I₂=I₃−4∫√Nν dνdv. Integrating η/ω in v gives 2ω at its endpoints. The remaining ν integrations reduce to the moments J_k=∫₀¹ ν^k/[√Nν (r²+(1−r²)ν)]dν with J₀=π/r and
     
    J_(k+1)=[π binom(2k,k)/4^k−r²J_k]/(1−r²).
     
One obtains I₀=π/2−2r²(J₀−5J₁+8J₂−4J₃), I₁=−4r(J₁−3J₂+2J₃), and ∫√Nν dνdv=π/8−2r²(J₁−2J₂+J₃). Simplification yields exactly the closed moment list above.

For absolute master convergence, use the unsimplified shape form before r,z substitutions: |γ|,|ξ|,|δ| are bounded, D_z factors are integrable against (1−z)^(3/2), and the factors b/(1+b) are bounded. The non-K shape density √[v(1−v)]/M is at most 1/[2√(λ(1−λ) μ(1−μ))] by AM–GM; the K part is the integrable arcsine density 1/√[v(1−v)]. This checks Fubini and convergence of the grouped expression, independent of any numerical cancellation at r=1. The explicit rational/log reduction narrows the single unknown tensor entry but does not assign it a zeta basis prematurely. No general weighted graph or entry-10 statement is implied.
## Exact one-dimensional reduction and a bounded primitive alphabet

The s variable above can in fact be integrated by a finite recurrence. Set u=s² and z=1−u in U,V,Z, so they are degree-at-most-two polynomials in u. Define polynomials in u, with r-dependent coefficients,

    P₁=(5/8)u Z,
    P₂=(u−3u²)U−2u²(1−u)V +(3r²/4)u² Z,
    P₃=(4/7)r²(1−u)u² U.

Direct substitution in the master gives

    J_p=4∫₀¹ (1−r²) Σ_(j=1)^3 Σ_k [u^k]P_j · I_(k,j)(r) dr,
    I_(k,j)(r)=∫₀¹ s^(2k)/(1−r²s²)^j ds .

There are at most degree-five numerator polynomials; the recurrence is finite:

    I_(k,0)=1/(2k+1),
    I_(k,j)=r^−2[I_(k−1,j)−I_(k−1,j−1)]    (k≥1,j≥1),
    I_(0,1)=atanh(r)/r,
    I_(0,j)=[2(j−1)(1−r²)^(j−1)]^−1 +(2j−3)I_(0,j−1)/[2(j−1)]    (j≥2).

The last relation follows by differentiating s/(1−r²s²)^(j−1); hence this is an exact elementary s integration, not a quadrature. It reduces the unsettled tensor coefficient to an explicit one-dimensional elementary integrand. Its rational factors have poles only at r=0, 1, −1. The only logarithmic factors are log r and atanh r=(log(1+r)−log(1−r))/2, at most once each, because the I moments have at most one atanh and the shape moments have at most one log. Thus J_p/π lies in the rational span of real regularized iterated integrals on [0,1] of weights ≤3 with letters {0,1,−1}. To see this without asserting period independence, shuffle the log product into weight-two iterated integrals; partial fraction the rational factors, integrate any pole of order ≥2 by parts to lower it while differentiating the log word, and use the known group integrability at the endpoints. Endpoint finite parts use only the same letters; the ordinary convergent grouped result is the same as the finite part. This establishes a precise alphabet/weight upper bound, not that any weight-three class actually has nonzero coefficient. A separate ordinary floating Gauss check in ht-contact-L4-double-tip-bridge-p2-master-sanity-check-2026-12-21.js gives J_p about 1.12845 at 128×128 and is only a sanity check, not a proof of its sign or value.
