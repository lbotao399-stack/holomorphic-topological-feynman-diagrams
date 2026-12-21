# A nonzero curved harmonic correction from actual local Fourier multiplication

Use the flat complex torus times S¹, with real complex-coordinate axis x and circle t both of period 2π. All profiles are independent of the other real complex coordinate. The operators act on the WHOLE Fourier lattice and on the rank-two exterior algebra. This is a genuine local multiplication model with finitely many source Fourier coefficients, not a compressed mode-space toy. The question concerns the first curved finite-dimensional harmonic transport correction, not a physical anomaly.

Use the [curved harmonic diagnostic](hepp_HT_compact_harmonic_curved_first_fixture.md) at the base:
ξ′_G(0)=Str_H[p_V C L G L G i_V +p_V G L G L C i_V −p_V G L C L G i_V].
At first order in a base strength λ we may replace transferred maps by bare p,i,P and keep only C_1=QV_1; the extra terms are O(λ²). Let a curvature Fourier coefficient be C_1=e^(ir·x) ωD with ω=dbar z∧dt and even matrix D, and choose the even scalar multiplication G=e^(ip·x)A+e^(iq·x)B. Set r=−p−q and assume p,q independent in the two Fourier directions. Only terms with one A and one B can return the harmonic starting mode to zero; the same-mode pairs cannot. The intermediate modes in the contributing traces are listed explicitly below. Thus no projected multiplication or unlicensed finite-mode truncation occurs.

## Exact color and momentum factor

Write v_k for P's contraction vector at mode k, v_0=0, and D_pq=ω(v_p,v_q), s=p+q. Then v_s=αv_p+βv_q, α=|p|²/|s|², β=|q|²/|s|². The harmonic supertrace of a two-contraction/two-form product is the signed determinant of its two contraction vectors; the sign is fixed by whether the surviving diagonal exterior degree is top or one. Applying this gives the following six contributions.

* In p C P G P G i, the order p then q then r has contraction modes p,s and gives β D_pq tr(D B A). The reverse internal order q then p then r gives −α D_pq tr(D A B).
* In p G P G P C i, the order r then p then q has modes r,−q and gives α D_pq tr(D B A). The order r then q then p has modes r,−p and gives −β D_pq tr(D A B).
* In −p G P C P G i, the order p then r then q has modes p,−q and gives +D_pq tr(D A B). The other order q then r then p gives −D_pq tr(D B A).

Consequently the exact coefficient is
(α+β−1) D_pq tr(D[B,A]) = −[2 p·q/|p+q|²] D_pq tr(D[B,A]).
In particular the scalar/commuting case cancels at this order for these local modes, as does orthogonality of momenta. Neither is a universal cancellation once the geometry and color are both nontrivial.

## Explicit local nonzero witness and replay

Take p=(1,0), q=(1,1), r=(−2,−1) in (x,t) directions. In convention Q*=−4ι_(dbar z)∂_z−ι_(dt)∂_t, one has v_k=−i(2k_x,k_t)/|k|². Thus D_pq=−1 and α+β−1=−2/5. Use the defining two-dimensional sl2 matrices A=E, B=F, D=H, with [E,F]=H and tr(H²)=2. Let V_1=i e^(ir·x)dt H, so QV_1=e^(ir·x)ωH exactly, from the holomorphic derivative Q along r_x=−2. Then ξ′_G(0)=−4λ/5+O(λ²). This is a strict nonzero curvature correction on a genuine compact flat torus with local sources. A real trigonometric implementation can replace V_1 by i(e^ir−e^−ir)dt H and G by cos(p·x)E+cos(q·x)F; the two fully conjugate mode triples give a nonzero multiple of the same result and mixed sign triples cannot meet momentum conservation.

The exact integer/rational replay below independently enumerates the two return orders in each term and obtains the three rational pieces 3/5, 3/5, −2 before summing −4/5. It applies the true reciprocal squared norm at each actual intermediate mode, including modes outside the original source list. No finite projection is made in either the proof or replay.

If one additionally wants a visibly nonnilpotent projected harmonic differential in the SAME family, add two constant source components μ(C_1 dbar z+C_2 dt) with a nonzero matrix commutator, using an independent small parameter μ. At λ=0 their compact harmonic transfer is exactly the constant connection and h²=μ² ω[C_1,C_2]≠0. The proven λ μ^0 coefficient −4/5 is unaffected, so both properties occur formally in the local family (and generically at sufficiently small parameters where the finite perturbation series converges). This last addition is optional: the local nonzero transport correction itself is already established at first λ. It does not imply an anomaly or nondecoupling in an actual flat gauge orbit.

## Complete metric and reality normalization

All three real coordinates x,y,t have period 2π, with z=x+iy and normalized harmonic average. The exterior basis is (dbar z,dt), Q=dbar z∧(∂_x+i∂_y)/2+dt∧∂_t and Q*=−4ι_(dbar z)∂_z−ι_dt∂_t in the corresponding flat form metric. Thus {Q,Q*}=−∂_x²−∂_y²−∂_t², and the stated P symbol is exact on the y-independent modes. The gauge-response derivative ξ′ uses U=e^(sG), differentiating once more in s at s=0 after forming ξ=∂_s log Ber A_U−Str_H(p_V G i_V), with V=λV_1 at the base. There is no physical-loop overall κ in this finite Jacobian difference; multiplying the wheel normalization would multiply the correction by κ.

For an explicitly REAL spatial implementation use G=cos(p·x)A+cos(q·x)B and V_1=i(e^(ir·x)−e^(−ir·x))dt D=−2 sin(r·x)dt D. The curvature coefficients at both r and −r are exactly ωD, since r_x=−2. The Fourier coefficients of each cosine are one half. By independence of p and q the only return triples with these curvature modes are (p,q,r) and (−p,−q,−r), each with the same ordered contributions as above multiplied by 1/4. In particular keeping the split-real matrices E,F,H gives −2λ/5+O(λ²) in this real-profile model. If a COMPACT-real color test is preferred, use A=E−F, B=i(E+F), D=iH. These matrices are anti-Hermitian; the real spatial profiles make G anti-Hermitian and V a one-form of anti-Hermitian matrices. Here [B,A]=−2D and tr(D[B,A])=4, while the same Fourier factor (α+β−1)D_pq=2/5 and the two 1/4 weights give +4λ/5+O(λ²). Thus the witness does not rely on using nonreal spatial labels or a non-unitary gauge orbit. The original complex-mode result remains exactly −4/5 in its stated normalization.

## Exact local Fourier replay

```javascript
const A=[[0,1],[0,0]], B=[[0,0],[1,0]], D=[[1,0],[0,-1]];
const mul=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0)));
const tr=a=>a.reduce((s,r,i)=>s+r[i],0);
const plus=(a,b)=>a.map((x,i)=>x+b[i]), neg=a=>a.map(x=>-x);
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const add=([a,b],[c,d])=>{let x=a*d+b*c,y=b*d,g=gcd(x,y);return [x/g,y/g]};
const pair=(a,b,col)=>[-2n*BigInt((a[0]*b[1]-a[1]*b[0])*col),BigInt((a[0]**2+a[1]**2)*(b[0]**2+b[1]**2))];
const p=[1,0],q=[1,1],r=neg(plus(p,q));let terms=Array.from({length:3},()=>[0n,1n]);
for(const [a,b,X,Y] of [[p,q,A,B],[q,p,B,A]]) {
 // Integer determinants; two P's contribute (-i)^2=-1.
 terms[0]=add(terms[0],pair(a,plus(a,b),tr(mul(mul(D,Y),X))));
 terms[1]=add(terms[1],pair(r,plus(r,a),tr(mul(mul(Y,X),D))));
 terms[2]=add(terms[2],pair(plus(a,r),a,tr(mul(mul(Y,D),X))));
}
const answer=terms.map(t=>t.join("/")),sum=terms.reduce(add).join("/");
if(answer.join(",")!=="3/5,3/5,-2/1"||sum!=="-4/5")throw Error(JSON.stringify({answer,sum}));

console.log(JSON.stringify({answer,sum}));
```
