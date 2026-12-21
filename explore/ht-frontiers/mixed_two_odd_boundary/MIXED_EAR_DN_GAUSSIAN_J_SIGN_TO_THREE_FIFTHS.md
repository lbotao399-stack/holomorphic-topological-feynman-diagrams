# Strict negative normalized J through passive b=3/5

For the same fixed reflected a=−1 Gaussian and true compensated DN observation, j(b)<−B_1(b)/400 for 3/10≤b≤3/5. Hence the complete certified negative band is 0<b≤3/5; the added normalized contribution is ≤−1/1440000. The portion [3/5,1], total J, and finite-width slope remain unresolved here.

## Uniform angular derivative upper of 7/125

In the signed Gaussian derivative from MIXED_EAR_DN_GAUSSIAN_J_SIGNED_ANGULAR_EXTENSION.md, use L/(L+d)^(3/2)≤2/(3√3√d), by maximizing at L=2d. Drop negative terms and keep the exact positive angular weight F⁴(3/2−2θ)_+. Its integral against dθ/√d is (−77/256)(2π/3)+(7121/5120)(√3/2)<.58. To verify substitute θ=(1−cos t)/2 with 0≤t≤2π/3; polynomial is 1/2−(5/4)c²+(5/4)c³−(15/32)c⁴+c⁵/16, c=cos t. Integrate powers via I_n=[sin(t)cos(t)^(n−1)+(n−1)I_(n−2)]/n at the endpoint. The last comparison uses 2π/3>2.09 and √3/2<.867. Integrating (1+λ)^−5 gives 1/4, so dot D<(.385)(.58)/4<7/125.

## Quantitative signed primitive

Keep S=−dot P+P/2. In the same rescaled representation and sign proof as MIXED_EAR_DN_GAUSSIAN_J_SIGN_TO_ONE_FIFTH.md, if θ≤1/2 its angular bracket is at most −g_+−2E θ H_− (the remaining combined terms are nonpositive). If θ≥1/2 its bracket is at most −(1−E)g_+−EH_−, retaining −g_++Eg_+ in the preceding comparison rather than dropping it. Here E=exp(−4bλ), and H_−=exp(−Qμ_-²)/√(L+d). On a bin b∈[a,b1], λ∈[s,t], θ∈[x,y], use Lmax=b1 t, Lmin=a s and Q≤q=Lmax/(Lmax+min(d(x),d(y))). Take E≥max(0,1−4Lmax), 1−E≥4Lmin/(1+4Lmin), g_+≥(1−q/3)max(0,2−4Lmax), and H_−≥(1−q max(μ_-(x)²,μ_-(y)²))max(0,2−4Lmax). The g+ lower uses h(z)≥z−z³/3. Both angular weights are nonnegative, and the F³ and λ kernel masses integrate exactly.

## Directed band guard

Run adjacent standalone MIXED_EAR_DN_GAUSSIAN_J_SIGN_TO_THREE_FIFTHS_REPLAY.js (Node). It uses BigInt fractions on [3/10,2/5], [2/5,1/2], [1/2,11/20], [11/20,3/5]; all four passed in V8. At each b-band, D is lowered by the same 576 boxes as MIXED_EAR_DN_GAUSSIAN_J_SIGN_TO_THREE_TENTHS.md; the lower for −S uses the preceding paragraph on those boxes, omitting the nonnegative contribution outside λ≤2. For P/2 use the earlier 51π/64 paired primitive upper, with b1 and a in the prefactor and damping respectively, including the full positive tail. If U≥0 or U≤0 the respective j/B upper is dot D+S−D/2 or dot D+S−D+P/2. The greater of both is guarded below −1/400 in each band. There is no log counterterm below b=1. On the added slice B≥exp(−4b)√b/20>1/1080, so integrating over length 3/10 proves the partial upper.