# Curvature of the harmonic gauge-orbit one-form

Use the flat complex torus × circle model with full local Fourier multiplication, Hodge homotopy P and harmonic projection Π from the [previous compact Fourier calculation](hepp_HT_local_Fourier_curved_harmonic_correction.md). For an even gauge direction G, define on the orbit
ω(G)=Str_H(p_V G i_V)=Str(RΠS G).
The bare harmonic heat defect is −κω. The finite transport matrix A_U=p_0 U i_V defines ξ=d log Ber A_U−ω; the earlier nonzero scalar-ray result was a component of ξ. A local scalar gauge-orbit counterterm for the bare harmonic form would require dω=0. This is a question about a finite-rank source term, not anomaly cohomology.

## Exact self-dual cancellation, including the local SU(2) fixture

Use the even pairing given by integration of exterior wedge times an invariant nondegenerate color bilinear form, and graded transpose ! defined by B(Tu,v)=(-1)^(|T||u|)B(u,T^!v). Both invariant symmetric and invariant skew pairings are allowed; for an even operator supertrace is preserved by this transpose. Exterior contraction is graded skew under the wedge pairing and a spatial derivative is skew by integration by parts on the compact product; hence P^!=P, Π^!=Π and Q^!=−Q. For local one-form multiplication with skew color, V^!=−V; for an even scalar gauge generator of skew color, G^!=−G. Since (P V)^!=(-1) V^! P^!=V P, we have R^!=S and (RΠS)^!=RΠS. Therefore
ω(G)=Str((RΠS G)^!)=−Str(G RΠS)=−ω(G),
so ω vanishes identically in a self-dual representation with its invariant bilinear form. This includes the defining SU(2) realization of the previous genuinely local curved fixture. Consequently its nonzero ξ is exactly the derivative of the chosen finite transport Berezinian, and has no two-generator curl. It is removable as a transport-choice term, not a nontrivial harmonic one-form. The same transpose argument makes the finite K−I version zero, since scalar heat operators share this transpose property.

## General color: explicit curl at a curved point

Take two even parameters G,H and compute near the base U=I. The previously proved transfer identities are denoted with p=p_V and i=i_V at the base. Since ξ vanishes at the base for ANY parameter, derivatives of the Maurer parameter itself do not affect dξ there. Differentiating its curvature expression in direction G with test H gives
ξ_(G;H)=Str_H[p C L G L H i +p G L H L C i−p G L C L H i].
For example in the exact Y,Z transport formulas, both X and Z vanish at U=I; differentiating Y leaves precisely the three terms displayed, because pL=Li=L²=0. Since d(d log Ber A)=0, dω(G,H)=−ξ_(G;H)+ξ_(H;G). This also accounts for the Maurer commutator in the orbit differential: using gauge vector fields, dω(G,H)=δ_Gω(H)−δ_Hω(G)−ω([G,H]).

At first base strength λ replace p,i,L by the bare harmonic maps and P. Let the linear curvature be C_1=e^(ir·x)θ D, θ=dbar z∧dt, and choose G=e^(ip·x)A, H=e^(iq·x)B, r=−p−q. Set Δ=θ(v_p,v_q) for the contraction symbols and v_(p+q)=a v_p+b v_q, a=|p|²/|p+q|²,b=|q|²/|p+q|². The three terms of ξ_(G;H) respectively have coefficient −a Δ tr(DAB), −b Δ tr(DAB), and −Δ tr(DBA). This follows by starting from harmonic mode zero, taking the successive local Fourier shifts; only the momenta p,q and −(p+q) or their indicated partial sums appear. The opposite response has coefficients with G,H swapped, the sign of Δ reversed, and the two color words exchanged. Consequently
dω(G,H) = λ (a+b+1) Δ tr(D{A,B}) + O(λ²).
The bracket of G,H is not ignored; it is incorporated through the exact exterior derivative identity above. This criterion tests the same actual local Fourier multiplication as the previous curved correction, not a truncated mode algebra.

## Real unitary non-self-dual fixture

Take real torus x,t periods 2π and p=(1,0),q=(1,1),r=(−2,−1), with Q*=−4ι_(dbar z)∂z−ι_dt∂t; then Δ=−1 and a+b=3/5. In the defining U(2) module use A=E−F, B=A+i(E+F), D=iI, with standard matrix units E=E12,F=E21. These are anti-Hermitian, [A,B]≠0 and tr(D{A,B})=−4i. Use real gauge profiles G=cos(p·x)A and H=cos(q·x)B and the actual base connection V=−2λ sin(r·x)dt D, so the linear curvature coefficients are θD at both ±r. Only the triples (p,q,r) and (−p,−q,−r) return to zero; each has gauge cosine weight 1/4 and gives the same value. The exact first curvature of the real orbit one-form is
dω(G,H)=(16i/5) λ+O(λ²).
The dependency-free rational replay below records the arithmetic. The torus Green homotopy is bounded on the Hilbert space, so these finite transfer maps are analytic near λ=0 and the nonzero first coefficient implies nonzero for small nonzero λ. The two orbit tangents DG,DH are independent already at λ=0 because their nonzero Fourier modes differ, and remain independent for small λ. Hence no smooth scalar counterterm on that local gauge-orbit neighborhood can have derivative ω: its mixed second derivatives would commute, contrary to the computed curvature. A transport-dependent path integral can still be defined, but is not an endpoint-only scalar correction.

The SU(2) and U(2) conclusions concern the bare harmonic finite-rank term separately. The full bulk response has its own curvature contribution and their sum comes from the original source functional, so this is not an anomaly or an obstruction to that functional's existence. It also does not assert a gauge-invariant completion of arbitrary curved backgrounds.

## Exact coefficient replay

```javascript
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const rat=(a,b=1n)=>{const g=gcd(a,b);return b<0n?[-a/g,-b/g]:[a/g,b/g]};
const add=([a,b],[c,d])=>rat(a*d+b*c,b*d), mul=([a,b],[c,d])=>rat(a*c,b*d), neg=([a,b])=>[-a,b];
const p=[1n,0n],q=[1n,1n],s=p.map((v,j)=>v+q[j]),sq=x=>x.reduce((a,b)=>a+b*b,0n);
const alpha=rat(sq(p),sq(s)),beta=rat(sq(q),sq(s));
const delta=rat(-2n*(p[0]*q[1]-p[1]*q[0]),sq(p)*sq(q));
// U(2): all traces recorded in units of i, both tr(DAB) and tr(DBA) equal -2i.
const tDAB=rat(-2n), tDBA=rat(-2n);
const xGH=neg(mul(delta,add(mul(add(alpha,beta),tDAB),tDBA)));
const xHG=mul(delta,add(mul(add(alpha,beta),tDBA),tDAB));
const domega_complex=add(xHG,neg(xGH)), domega_real=mul(rat(1n,2n),domega_complex);
if(domega_real.join("/")!=="16/5")throw Error(domega_real.join("/"));
console.log({alpha:alpha.join("/"),beta:beta.join("/"),delta:delta.join("/"),xiGH_in_i:xGH.join("/"),xiHG_in_i:xHG.join("/"),domega_real_in_i:domega_real.join("/")});
```
