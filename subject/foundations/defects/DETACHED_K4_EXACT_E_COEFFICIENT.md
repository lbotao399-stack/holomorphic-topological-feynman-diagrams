# Exact scalar evaluation of the detached K4 endpoint coefficient

Use the low K4 and source of DETACHED_UNBALANCED_K4_POSITIVE_PREFIX.md. This computes the magnitude of the reference lone-01 channel (and hence of E in DETACHED_K4_NAMED_WINNING_LABELS.md). The final section also evaluates the mixed coefficient M relative to E. No numerical quadrature is used to define the result.

By positive scalar period S we mean the integral of the exact Wick numerator W=8 a u (b v+c w)[d(u−v)+e(u−w)] times ∏g_e^{3/2}/[τ_o(det P)^{3/2}] over positive conductance rays (projective log measure, one scale fixed). Here P is the real signed Laplacian, τ_o the ordinary reduced weighted spanning-tree determinant, and (a,b,c,d,e,f) are in edge order (01,02,03,12,13,23). All factors including scale are thereby unambiguously specified. The result is

    S = 2π/9.

For the original real heat normalization π^{-1/2} per edge, the real Gaussian gives π² and the Wick contraction gives a factor 1/2, so the low coefficient has absolute magnitude S/(2π)=1/9 when the holomorphic Gaussian has the repository's unit conductance normalization 1/(∏t_e τ_o). The independent high heat time slot has magnitude 1 with its π^{-1/2} normalization. A global orientation or image coefficient can still flip the signed coefficient; the stated magnitude is independent of it.

## First exact elimination: reflected edge

Let τ be the ordinary tree polynomial after deleting 01, and let C be that four-terminal network's effective conductance between 0 and 1. The graph deletion has ordinary Laplacian rank three. Inserting the signed row (+1,+1,0,0) into its full real Laplacian gives det P=4 a τ, by the rank-one determinant lemma and the fact that the deleted graph Laplacian adjugate is τ times the all-one matrix. The ordinary determinant with edge 01 inserted is τ_o=τ(1+a/C), and u=(a+C)^−1. Kirchhoff conservation at both active endpoints gives b v+c w=d(u−v)+e(u−w)=1−a u. Thus W=8 a C²/(a+C)^3. Substituting det P and τ_o and integrating da/a at fixed other scale reduces the reflected edge to

    ∫₀∞ C³/(a+C)^4 da = 1/3.

No f-dependent or angle-dependent factor has been dropped. The remaining scalar is 1/3 times the projective log integral ∏_{b..f} g_e^{3/2}/τ^{5/2}.

## Bridge conductance and root-split scale

Set b=B x, d=B(1−x), c=D y, e=D(1−y), fix B+D=1, and let X=x(1−x), Y=y(1−y), m=B x+D y. The tree polynomial is

    τ=BD(BX+DY)+f m(1−m).

For example this follows directly by determinant or via the correction fBD(x−y)^2 to the coefficient (B+D)(BX+DY) of f before setting B+D=1. The projective measure before f integration is f^{1/2} B² D² sqrt(XY) dB dx dy df, with 0<B,x,y<1. This is obtained either by dividing the cone Lebesgue density by its dilation coordinate or from logarithmic coordinates and the projective invariant integrand. The f integral is the elementary Beta B(3/2,1)=2/3. Therefore

    S=(2/9) ∫ B(1−B) sqrt(XY) / [(BX+(1−B)Y)(m(1−m))^{3/2}] dB dx dy.

For x>y use m=y+B(x−y) and r=sqrt(m/(1−m)). Put Q=(1−x)(1−y). Since BX+(1−B)Y=xy+(1−x−y)m, the B integrand, without sqrt(XY), becomes

    2/(x−y)^3 [−1−1/r²+1/(xy+Q r²)] dr,

between r_y and r_x. The identity follows by multiplying both sides by r²(xy+Q r²). The primitive in square brackets is −r+1/r+atan(r sqrt(Q/(xy)))/sqrt(xy Q). Multiplying endpoint difference by sqrt(XY), and writing x=sin²θ, y=sin²φ, gives exactly

    θ−φ − (1/2)sin(2(θ−φ)).

The integrand is symmetric before restricting x>y; use factor two.

## Final angular integral

With d=θ−φ and h=θ+φ, x−y=sin d sin h, dx dy=(sin²h−sin²d) dd dh/2, and d<h<π−d, 0<d<π/2. Integrating h via the two elementary csc primitives gives

    S=(4/9) ∫₀^{π/2} [(d−sin d cos d)/sin³d]
                [(1+cos²d)log cot(d/2)−cos d] dd.

All preceding integrations can be applied to positive integrands; the expression above is integrable at zero (only a logarithm remains). Set t=cos d, H(t)=acos t−t√(1−t²). The second factor divided by (1−t²)² is precisely d[(t atanh t−1)/(1−t²)]/dt. The integral is thus

    [H(t)(t atanh t−1)/(1−t²)]₀¹
        +2∫₀¹ (t atanh t−1)/√(1−t²) dt
    = π/2 − π + 2(π/2) = π/2.

The upper boundary vanishes since H is O((1−t)^{3/2}) there. The last positive term uses ∫ t atanh t /√(1−t²) dt=π/2 over (0,1), integrating by parts with primitive −√(1−t²) for t/√(1−t²). This completes the exact value.

Cold numerical diagnostics: high-precision angular quadrature with lower endpoint 10^-15 yields 1.57079632679484897666 versus exact π/2=1.57079632679489661923, a discrepancy consistent with the omitted positive logarithmic tail. Independent tensor Gauss–Jacobi on the earlier three-dimensional expression approaches 2π/9=0.6981317008, giving 0.6722454, 0.6850071, 0.6937157 at orders 50,100,300; corner convergence is slow. These diagnostics play no role in the proof.

## Exact mixed coefficient and all eight physical values

The same elimination also determines M. Apply the (1 2) permutation from DETACHED_K4_NAMED_WINNING_LABELS.md, so edge 01 is reflected but the +1 source is now at site 2, with site 1 passive and the sink at 0. Let q in (0,1) be the fraction of this unit injection absorbed at site 1 when both endpoints 0,1 are grounded in K4−01. In the ordinary reduced 01 problem, linear elimination of the two internal sites gives u=q/(a+C): q is the induced load at the passive endpoint and C the same effective conductance as before. Explicitly, for B=b+d, D=c+e, q=[d(D+f)+e f]/[BD+f(B+D)]. Positivity and q<1 follow both from this expression and the analogous expression with d,e replaced by b,c for 1−q.

Kirchhoff now gives d(u−v)+e(u−w)=−a u by passivity, and b v+c w=1−a u at the sink. Therefore the magnitude of the Wick numerator is 8 a² u²(1−a u). Inserting the same P and τ_o and integrating the reflected a with its log measure gives the exact replacement for 1/3 in the previous calculation:

    ∫₀∞ C a q²/(a+C)^3 [1−a q/(a+C)] da = q²/2−q³/3.

The five-edge positive projective measure ∏g^{3/2}/τ^{5/2} dlog g is invariant under exchanging the grounded endpoints 0 and 1. This permutes b↔d, c↔e, fixes f and sends q→1−q while retaining the site-2 injection. Since (q²/2−q³/3)+((1−q)²/2−(1−q)³/3)=1/6 pointwise, its average with respect to the same measure is exactly 1/12. It follows that |M|=|E|/4. The preceding independent orientation and sign theorem establishes M=E/4, not its negative.

Thus K(α,β,γ)=E[αβ+(γ(α−β)−α−β)/4]. Every one of the eight admissible physical labels has nonzero complete inward lower chain for sufficiently small positive localization width; the factors in brackets are ±1/2 or ±3/2. The named label (-1,-1,+1) has K=3E/2, projective scalar magnitude π/3 and normalized full localized magnitude 1/6. This last exact constant is a limit as the support widths shrink after Schwinger cutoff removal, not the value at any arbitrary finite width. The finite-width nonzero conclusion remains by convergence, with no explicit width threshold.

[Independent tree-polynomial and endpoint check](check_detached_k4_exact_scalar.py).
