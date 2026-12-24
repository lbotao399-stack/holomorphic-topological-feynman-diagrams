# Elementary closed form for the global higher-mode leading constant

Canonical fixed real positive phase-paired mixed K5 2244343341 only.
For the whole physical spectral tail R_K, the exact global scaling
proof gives K⁵R_K → C_*, with C_*=(7/10)sqrt(π) I and

    I = ∫₀¹∫₀¹ (1−q²)(1+6q²+q⁴)(1−t)^3
                sqrt[t(1−q²(1−t))] dq dt.

The factor 7/10 already includes the physical 128sqrt(π)
normalization, actual collision weight 7/(960π²), and Euclidean
channel prefactor 3π²/4. No further phase or raw coefficient
scale multiplies C_* in the independent physical finite bound.

## Exact real triangle reduction

Set r=sqrt(1−t), z=q r. Expand the polynomial in q, obtaining

    I = 2 Σ_(j=0)^3 p_j ∫_(0≤z≤r≤1)
          r^(6−2j) z^(2j) sqrt(1−r²) sqrt(1−z²) dz dr,
    p=(1,5,−5,−1).

The original (1−t)^3 is r^6, dt gives 2r dr, and dq=dz/r.
Now r=sin θ, z=sin φ turns each triangle into the integral of
f_n(θ) f_m(φ) on 0≤φ≤θ≤π/2, where f_n(θ)=sin^(2n)θ cos²θ.
These are finite cosine polynomials, not an elliptic obstruction.

For ζ=exp(2iθ), sin²θ=(2−ζ−ζ^(-1))/4 and
cos²θ=(2+ζ+ζ^(-1))/4. Laurent multiplication gives cosine vectors
a_l of f_n and b_k of f_m (double the positive-index Laurent coefficient,
and leave the constant coefficient unchanged). Integrating in φ
first gives b_0 θ+Σ_(k>0) b_k sin(2kθ)/(2k).
The needed outer integrals over [0,π/2] are:

    ∫ θ dθ = π²/8;
    ∫ θ cos(2lθ)dθ = [(-1)^l−1]/(4l²) for l>0;
    ∫ cos(2lθ)sin(2kθ)dθ = (s_(k+l)+s_(k−l))/2,
    s_0=0 and s_h=(1−(-1)^h)/(2h) for nonzero integer h.

The exact triangular table (outer n, inner m) is

    (3,0): +7/360 + (5/2048)π²
    (2,1): +1/360 + (1/1024)π²
    (1,2): −1/360 + (1/1024)π²
    (0,3): −7/360 + (5/2048)π².

The antisymmetric p weights cancel π² exactly. Hence
I=2/15 and C_*=7sqrt(π)/75; the independently proved next physical
coefficient is −5 C_*/2=−7sqrt(π)/30.

Run python3 ht_mixed_K5_higher_modes_exact_tail_constant_elementary_20261221.py
(SHA f38c76c10e81f211bb1c546825b082c11be5af620e3b314952366ff51b41660c).
Exact Fourier arithmetic and rational Machin bounds give directed
C_* interval [0.165429026084514829214495,
               0.165429026084514829214496].
The separate binomial/Beta replay at N=128 uses no Fourier reduction
and encloses this interval: [.165429018852783561,.165429027154304664].
Use only the exact finite even phase inequality, with the 24-decimal
outward C_* bound, for a finite-K physical archive update.
