# Explicit unit-sphere pointwise Ward response from one degree-one harmonic

Use the actual directed scalar matter wheel on UNIT round S² × circle of length 2π, with Q_Σ*Q_Σ normalized to the usual scalar Laplacian L_l=l(l+1). Let Y=cos θ be the real zonal degree-one harmonic. Take the t-independent curved probe V=(b+λY)dt times the compact color generator T, and gauge primitive f=Y T. A scalar single charge q=1 suffices. These are explicit low angular profiles, not truncations of virtual modes. We compute the mixed pointwise bulk gauge response coefficient λb; no full anomaly claim.

## Fixed-k trace is a positive spectral square

Let k be integer circle momentum and let m=k²+b q k. The constant normal connection dresses the propagator to (Q_Σ*−ikι_dt)(Δ_Σ+m)^(-1) for k≠0. At strictly positive heat cutoffs replace the resolvent factor by
g_(ε,L)(s,k;b)=w(s+k²)/(1+bqk w(s+k²)),  w(a)=∫_ε^L exp(−ta)dt.
Indeed the constant normal insertion has {Q_Σ*−ikι_dt, M_dt}=−ik, and P V P consequently reduces to the same contraction times squared w. For small |bq| all these weights are positive and bounded by 2/(s+k²), uniformly in cutoffs. The harmonic projection term vanishes by the circle-zero normal-degree argument: all profiles preserve k and Π enforces k=0, where no normal contraction is available. The k=0 bulk trace likewise vanishes.

Let X=M_(bar∂Y) map scalars to (0,1)-forms, B=M_Y on functions and Y_1=M_Y on (0,1). C=λ T (bar∂Y)∧dt. Split the exterior degree-one trace into the holomorphic-form input and the dt input: the hol input is first lowered by Q_Σ*, then curvature raises to the top, and the left normal contraction contributes +ik with the degree-one trace minus; the dt input is first lowered normally by −ik, then curvature raises to top, and the left holomorphic contraction restores dt with the degree-one trace minus. Thus the exterior trace at fixed k and removed cutoff, with the λ/color factors omitted, is
ik Tr_0[Q_Σ* G_1 X G_0 B − Q_Σ* G_1 Y_1 G_1 X],
where G_j=(Δ_j+m)^(-1). The same formula holds with both G weights replaced by their finite cutoffs. Terms with any other exterior degrees vanish.

Use orthonormal scalar spherical harmonics F_i and form basis η_i=bar∂F_i/√L_i for L_i>0 (there is no harmonic (0,1) form on S²). The Leibniz identity gives X_ij=√L_i B_ij−√L_j (Y_1)_ij, with the second term absent at L_j=0. Since both profile-multiplication matrices are Hermitian, swapping i,j in the form term shows that the bracket equals the nonnegative square
F(m)=Σ_(i>0,j≥0)|X_ij|²/[(L_i+m)(L_j+m)].
This is a Hilbert–Schmidt square: G_j^(1/2)∈S⁴ in two dimensions and X is bounded. The separated original trace terms are trace class too (the derivative resolvent is in S^p for p>2, the plain resolvent in S^p for p>1). Thus the manipulation is not a cancellation of undefined operator traces. Finite cutoffs have the same square with g_i g_j.

## Exact angular-band evaluation for Y=cos θ

In each conserved azimuthal mode μ, scalar cos θ multiplication B connects only l↔l±1, with entry
B_(l,μ;l−1,μ)=sqrt[(l²−μ²)/((2l−1)(2l+1))].
For the form matrix use the local complex gradient in the ordered spherical frame. Its Hermitian contraction has a symmetric gradient piece and an antisymmetric cross term. The symmetric piece integrates by parts to (L_i+L_j−2)B_ij/2, since ΔY=2Y. For fixed μ, the cross term is, up to orientation sign, the integral −μ∫Y(f_i f_j)'dθ for the radial spherical harmonics. It equals −μ δ_ij by Y′=−sin θ and radial orthogonality (boundary terms vanish when μ≠0; the term is identically zero when μ=0). Thus √L_i L_j (Y_1)_ij equals (L_i+L_j−2)B_ij/2 plus a diagonal signed μ term. Consequently |X|² has only the diagonal and adjacent angular bands:
- Diagonal l≥1: summing μ²/L_l gives (2l+1)/3.
- For l↔l−1: Σ_μ B²=l/3. Direction i=l,j=l−1 multiplies by (l+1)/l, giving (l+1)/3; the reverse gives (l−1)/3, zero when l=1.
Combining and telescoping the adjacent band using L_l−L_(l−1)=2l gives the EXACT scalar series
F(m)=(1/3)[1/m+Σ_(l≥1)(2l+1)/(L_l+m)²].
No virtual modes have been cut off.

## Nonzero compact response and certified tail

With T=i q on one channel, the original gauge variation coefficient is
δW/κ = −i λ q² Σ_(k≠0) k F(k²+b q k)+O(λ²)
at the tested first order in the nonconstant probe. The pair k,−k is taken together; at b=0 it cancels. For a finite charge multiplet the λ b coefficient is +i (Σ q³) S, with
S=−Σ_(k≠0) k² F′(k²)>0.
In particular scalar q=1 has strictly nonzero actual pointwise variation. This pure-normal example is cancelled between self-dual ±q charges, as its color moment is cubic; it is DIFFERENT from the self-dual two-generator harmonic-curl fixture.

Exact analytic bounds follow from
−F′(m)=(1/3)[m^(−2)+2Σ_(l≥1)(2l+1)/(L_l+m)^3].
The sum is at most 3/(4m²), since 2l+1≤(3/2)(L_l−L_(l−1)) and the decaying-denominator integral telescopes. Therefore π²/9 ≤ S ≤ 5π²/18. A much narrower certified interval uses k≤32 and l≤48 in this exact positive series. The omitted inner l tail at each k is at most k²/(L_48+k²)² after pairing ±k; the omitted circle tail is at most 5/(3·32). The BigInt rational replay below gives 1.591507 ≤ S ≤ 1.644911 with outward rounding.

At positive heat cutoffs differentiate the weight w/(1+bqkw) at b=0: derivative is −qk w². Since 0≤w≤1/(L_l+k²), the differentiated squared-matrix spectral sums are dominated by the same positive tail above, uniformly in both heat cutoffs. More generally the paired small-b expression is dominated by C|b|/k² using the denominator bounds. Thus no conditional sum is rearranged to obtain the response. The finite heat Ward defect itself disappears at these mixed coefficients by the round-sphere parity estimates of the [round-sphere cutoff analysis](hepp_HT_round_sphere_first_harmonic_curl_cutoff.md) and the harmonic normal-degree rule (the retained Π sector has k=0 and no normal contraction). Consequently this is an actual cutoff-removed pointwise directed variation, not merely a curl or a nonzero isolated harmonic term. It is an off-shell source result only, not an anomaly statement.

## Exact spectral-tail replay

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const frac=(a,b=1n)=>{const g=gcd(a,b);return [a/g,b/g]};
const plus=([a,b],[c,d])=>frac(a*d+b*c,b*d);
function enclose(K,N){
let lower=[0n,1n],inTail=[0n,1n];const H=BigInt(N*(N+1));
for(let kk=1;kk<=K;kk++){let k=BigInt(kk),m=k*k;
 lower=plus(lower,frac(2n,3n*m));
 for(let l=1;l<=N;l++){let d=BigInt(l*(l+1))+m;lower=plus(lower,frac(4n*m*BigInt(2*l+1),3n*d*d*d));}
 inTail=plus(inTail,frac(m,(H+m)*(H+m)));
}
const upper=plus(plus(lower,inTail),frac(5n,3n*BigInt(K)));
const scale=1000000n;
return {K,N,lower_floor_millionths:String(lower[0]*scale/lower[1]),upper_ceil_millionths:String((upper[0]*scale+upper[1]-1n)/upper[1])};}
const out=enclose(32,48);if(+out.lower_floor_millionths<=0)throw Error("positivity failure");

console.log(JSON.stringify(out));
```
