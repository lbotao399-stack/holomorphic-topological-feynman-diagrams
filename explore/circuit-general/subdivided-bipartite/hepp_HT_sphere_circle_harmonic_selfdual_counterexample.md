# Untwisted genus-zero scalar Dolbeault module: self-dual color no longer suffices

Work on a compact Riemann sphere Σ×S¹ with the untwisted scalar Dolbeault complex Ω^(0,*) on Σ, tensored with the exterior de Rham complex of the circle of length 2π. Color is an ordinary compact representation. The object is the finite-rank harmonic orbit one-form ω(G)=Str_H(p_V G i_V), not the full Ward functional. This note computes its actual local-source two-generator curvature, unlike a formal obstruction from the lack of flat Fourier coordinates.

Let F(z) be a smooth real nonconstant eigenfunction of Q_Σ*Q_Σ on scalars, eigenvalue ℓ>0, and set c=⟨F²⟩ with normalized volume. Write θ=Q_Σ F, so Q_Σ*θ=ℓF. In genus zero the spatial Dolbeault harmonic space consists of constants in degree zero and has no (0,1) harmonic forms. On the product the harmonic space is therefore spanned by constants and dt. Fix a compact Lie generator T with eigenvalues i q, and choose all profiles in this one direction. They act independently on each real charge. At the constant flat base bT dt, transfers i,p are still bare. At circle momentum n the dressed homotopy is
L_h=(Q_Σ*−i n ι_dt)/(Δ_Σ+n²+h n),  h=bq,
on harmonic/eigenmode subspaces, away from the excluded joint zero mode. In particular
L_h(F dt at n)=−in F/(ℓ+n²+h n),
L_h(θ∧dt at n)=[ℓ F dt+i n θ]/(ℓ+n²+h n).
On the spatial constant subspace put ℓ=0 in the scalar/normal formula. These relations fix the signs and normalize the product Kähler/de Rham Laplacian. All computations are for sufficiently small b, so nonzero-mode denominators stay away from zero.

## Exact all-closed SU(2) counterexample to self-duality sufficiency

Choose the actual local source and two compact gauge profiles
V=[b+λ F(z)cos(2t)]dt·T,
G=F(z)cos(t)·T,  H=cos(t)·T.
The base source is genuinely curved at λ≠0, with QV=λ θ∧dt cos(2t) T. These are true gauge directions since their infinitesimal variations are QG,QH in the commuting Cartan direction. Their tangents are independent already at zero parameters (F is nonconstant). At first λ use the exact two-generator finite-rank formula from the earlier note,
ξ_(G;H)=Str_H[p C L G L H i+p G L H L C i−p G L C L H i],
and dω(G,H)=−ξ_(G;H)+ξ_(H;G), since ξ=d log Ber A_U−ω and ξ vanishes at the base for every tangent.

For one complex triple take both gauge circle modes p=q=+1 and the curvature mode r=−2. Temporarily omit the common Fourier amplitudes and the color trace. Set A_h=ℓ+4−2h, B_h=ℓ+1−h. In ξ_(G;H) the first term is zero: the right normal contraction leaves a scalar and the next P kills it. The second term starts with C on harmonic degree zero, producing θ∧dt. Its two normal/holomorphic paths through r and −p give −i cℓ/(A_h B_h). The third term starts with H acting on harmonic dt, contracts with −i/(1+h), then C and the holomorphic contraction give a dt output; the degree-one trace minus and the explicit term minus leave −i cℓ/[(1+h)B_h]. In ξ_(H;G) only the second term survives after harmonic projection. The θ∧dt first yields ℓF dt/A_h, multiplying by the other spatial F gives F² dt at mode −q, and the final normal contraction contributes +i/(1−h). The competing holomorphic part averages to zero by p_Σ Q_Σ*=0. Thus this term is +i cℓ/[A_h(1−h)]. No product has been artificially projected in the middle: after the only F² or Fθ multiplication, the subsequent PROPAGATOR commutes with the spatial harmonic projection and the last mode multiplication is spatially constant, so only the constant-projected coefficient can return to H. All other Fourier/circle triples are excluded by momentum conservation except simultaneous negation.

The resulting positive-mode difference is i cℓ S(h), where
S(h)=1/[A_h(1−h)]+1/(A_h B_h)+1/[(1+h)B_h]
=2(ℓ+3−3h)/[(ℓ+4−2h)(ℓ+1−h)(1−h²)].
Under simultaneous reversal of the circle modes the normal derivative flips, so the other triple contributes −i cℓ S(−h). All three cosine amplitudes are 1/2. Multiplying color tr_channel(T³)=−i q³ gives
dω(G,H)=λ cℓ/8 Σ_q q³[S(bq)−S(−bq)] + O(λ²).
The derivative S′(0)=12/[(ℓ+4)²(ℓ+1)²] is strictly positive. Thus the coefficient of λ b is
3 cℓ/[(ℓ+4)²(ℓ+1)²] · Σ_q q⁴.
Normalize Q_Σ*Q_Σ on scalars to the positive Riemannian Laplacian. For a unit round sphere take the real first spherical harmonic with ℓ=2, normalized c=1, and the genuine self-dual defining SU(2) weights q=±1. The coefficient equals +1/27, hence this harmonic two-generator one-form is not closed for small real curved backgrounds. All test profiles are real with anti-Hermitian generator T; the gauge directions are genuine unitary orbit directions. This is an actual genus-zero compact counterexample, not a mode-space truncation.

The same test works for ANY nontrivial compact reductive Lie action: choose a Cartan generator with a nonzero weight. All q are real, so Σ q⁴>0 without any color-sign assumption. Consequently for the UNTWISTED scalar genus-zero module universal harmonic closure forces trivial Lie action; trivial action is plainly sufficient. This sharp result is specific to the harmonic/cohomological realization here, not a general criterion for arbitrary Riemann-surface modules.

## Odd-moment check and why the torus proof does not transplant

With G=FT, H=cos(t)T and V=[b+λ F sin(t)]dt·T, repeat the same paths with p=0,q=1,r=−1. The positive complex triple gives ic[(1−h)^(-1)+(1+h)^(-1)] before Fourier and color factors; the opposite triple flips sign. The sine curvature coefficients flip too, so the two triples add, giving dω=iλ c Σ q³/(1−b²q²)+O(λ²). Thus the old Cartan odd-moment / self-duality NECESSITY also survives independently; the previous cosine test is strictly stronger on genus zero.

The torus sufficiency used a nondegenerate integrated exterior pairing on the SAME coefficient module, hence a holomorphic nowhere-zero volume factor to pair the Dolbeault top anti-holomorphic degree. Untwisted scalar Dolbeault on the sphere lacks such a volume, and its harmonic exterior dimensions are already unbalanced in the holomorphic direction. Serre duality pairs this complex with its canonical-bundle-twisted dual, not with itself. Thus a color self-duality alone cannot supply the graded transpose used for the torus. This does not rule out separate formulations with spin/cotangent coefficients designed to pair with their own twisted duals; those would be different complexes. The explicit example above concerns finite harmonic-splitting curvature, not a physical anomaly or a conclusion about the full bulk Ward response.

## Exact rational replay

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const r=(a,b=1n)=>{let g=gcd(a,b); return b<0n?[-a/g,-b/g]:[a/g,b/g]};
const ad=([a,b],[c,d])=>r(a*d+c*b,b*d), ng=([a,b])=>[-a,b], mu=([a,b],[c,d])=>r(a*c,b*d), iv=([a,b])=>r(b,a), show=x=>x.join("/");
const zp=r(0n), un=r(1n), two=r(2n);
const A=(a,b)=>[ad(a[0],b[0]),ad(a[1],b[1])], N=a=>a.map(ng), M=(a,b)=>[mu(a[0],b[0]),ad(mu(a[0],b[1]),mu(a[1],b[0]))];
const I=([v,d])=>[iv(v),ng(mu(d,mu(iv(v),iv(v))))];
const cn=n=>[r(BigInt(n)),zp], h=[zp,un];
function check(ell){const a=A(cn(ell+4),N(M(cn(2),h))), b=A(cn(ell+1),N(h)), plus=A(cn(1),h),minus=A(cn(1),N(h));
 const gh=N(A(M(I(a),I(b)),M(I(plus),I(b)))); // ξ_GH/(i c ℓ)
 const hg=M(I(a),I(minus));
 const diff=A(hg,N(gh));
 const alt=M(M(M(cn(2),A(cn(ell+3),N(M(cn(3),h)))),I(a)),M(I(b),I(A(cn(1),N(M(h,h))))));
 if(diff.map(show).join(",")!==alt.map(show).join(","))throw Error("rational Ward mismatch");
 const expected=r(12n,BigInt((ell+4)**2*(ell+1)**2));
 if(show(diff[1])!==show(expected))throw Error("first b jet mismatch");
 return {ell,complex_triplet:diff.map(show),su2_real_lambda_b:show(mu(diff[1],r(BigInt(ell),2n)))};
}
const out=[1,2,3,5].map(check);
if(out[1].su2_real_lambda_b!=="1/27")throw Error("sphere fixture");

console.log(JSON.stringify(out));
```
