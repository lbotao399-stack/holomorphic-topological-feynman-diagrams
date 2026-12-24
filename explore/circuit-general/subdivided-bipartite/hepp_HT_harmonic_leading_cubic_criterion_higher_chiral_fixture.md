# Leading harmonic orbit curvature criterion and a higher chirality witness

Use the flat compact complex torus × S¹ source model with rank-two exterior algebra, harmonic Hodge projection Π, and ordinary finite-dimensional color representation ρ of a compact reductive Lie algebra. The object is the bare finite-rank harmonic one-form ω_V(F)=Str(R Π S F), with R=(I+PV)^(-1), S=(I+VP)^(-1), along true gauge directions δ_F V=QF+[V,F]. This is a splitting term in the regulated/removed Ward relation, not the full physical gauge response or an anomaly.

## Necessary and sufficient leading criterion

At first order in a curved base V=λV1, write C1=QV1. For local Fourier modes G=e^(ip·x)A, H=e^(iq·x)B and curvature C1=e^(ir·x) Ω D with r=−p−q, Ω=dbar z∧dt, put Δ=Ω(v_p,v_q), where v are the P contraction symbols. For p,q both nonzero and p+q≠0 let a=|p|²/|p+q|² and b=|q|²/|p+q|². Then the exact leading contribution is
dω(G,H)=λ (a+b+1) Δ tr(ρ(D){ρ(A),ρ(B)})+O(λ²).
Indeed write ξ=d log Ber A_U−ω. At the base ξ vanishes for every direction, and its first mixed variation with directions G,H is the three-curvature-piece formula of the [two-generator computation](hepp_HT_harmonic_orbit_two_generator_curvature.md):
ξ_(G;H)=Str_H[p C P G P H i+p G P H P C i−p G P C P H i]+O(λ²).
The two outer placements give −(a+b)Δ tr(DAB), the middle −Δ tr(DBA). Swapping G,H flips Δ and exchanges matrix words; dω=−dξ gives the displayed symmetric trace. This calculation uses local multiplication and the full Fourier return rule. If r=0 the linear curvature Fourier coefficient QV at that mode is zero; if a gauge mode is zero, the relevant leading two-P paths are killed by PΠ or have collinear signs. Thus these exceptional modes supply no independent leading term.

Linearity over Fourier modes proves sufficiency: vanishing d_ρ(D,A,B)=tr ρ(D){ρ(A),ρ(B)} for all Lie directions forces every leading local coefficient to vanish. Conversely choose p=(1,0),q=(1,1),r=(−2,−1) and any colors making d_ρ nonzero. A pure normal base Fourier coefficient realizes C1 at r, with Q* convention −4ι_(dbar z)∂z−ι_(dt)∂t, Δ=−1 and a+b=3/5. Real cosine gauges and the real sine normal base give the same coefficient up to factor 1/2, because only the simultaneously conjugate triples return. This detects any nonzero cubic invariant for real compact Lie directions as well. Hence d_ρ=0 is necessary and sufficient for universal vanishing of the FIRST (linear-base) two-generator curvature. It is not sufficient at higher order. Self-duality of the whole representation does imply ω≡0 by the graded transpose argument of the previous note.

## Chiral weight example with both linear and cubic charge sums zero

Take U(1) with charges q=(−9,−5,−1,7,8). Their sums Σq and Σq³ are zero, but Σq⁵=−12600. The multiset is not sign-symmetric. These are explicit linear and cubic trace checks; no assertion about physical anomalies is needed. Use real compact generator T=i diag(q), x,t periods 2π, and real trigonometric gauge directions
G=sin x ·T,  H=cos t ·T.
Take three independently labeled real base profiles
V=(λ1 cos(x+t)+λ2 cos x+λ3 cos x) dt ·T.
All are smooth periodic and literal local multiplication; the repeated cos x profiles are independent source labels, not an assumption of independent directions. The gauge directions are independent. The base is curved when coefficients of the nonconstant profiles are nonzero.

In the abelian case the true gauge variation is δ_G V=QG and [G,H]=0, so dω=δ_Gω(H)−δ_Hω(G). At λ1λ2λ3 the two resolvents of RΠS have FOUR multiplication vertices, three from V and one from this QG (or QH). Signs from (−PV),(−VP) give the common factor +. The single Π forces its intermediate momentum to zero, fixing the starting loop mode for every word: anchor the scalar H, traverse the right factors V P up to Π, then the left P V factors to close. A derivative arm at mode k has v_k=−i(2k_x,k_t)/|k|², v_0=0; QG supplies i(p_x/2,p_t). In particular the four P phases cancel, and the remaining i from QG is accounted for exactly. The replay enumerates 24 permutations of the FOUR multiplication labels for each of five Π placements. This is an enumeration of every genuine zero-mode return path, not a truncation of the continuum Fourier space; intermediate sums are evaluated at their actual lattice modes.

For a useful complex check choose G mode p=(1,0), H mode q=(0,1), and the three base labels at modes (−1,−1),(−1,0),(1,0), all normal. In units i·tr(q⁵), the five traces of δ_Gω(H) are
(−21/10, −3/10, 0, −3/10, −21/10), with sum −24/5.
The δ_Hω(G) terms vanish identically: QH and all background forms are normal, so the tangential exterior generator cannot be saturated. For the real profiles above there are six momentum-matching sign assignments. In the same enumeration the complex geometric sums are (in the order specified by the replay) ±24/5 twice and ±18/5 once, paired by simultaneous negation. Multiplying by the sine phase for G and the four cosine amplitudes gives the exact real-profile geometric coefficient −3/8 in units tr(T^5). Since tr(T^5)=−12600 i, the λ1λ2λ3 coefficient of dω is +4725 i, strictly nonzero.

This is genuinely the next possible base order for the abelian fixture: using graded transpose for the exterior pairing alone (scalar color factors commute), reversing the P and V factors gives ω(V,F)=ω(−V,F). Thus only even numbers of V occur in ω; replacing one by QG leaves odd base degree in dω. The linear degree is identically zero by the cubic trace criterion, but the cubic degree calculated above survives. The independent rational replay below verifies the complex five placements, the real result and all charge sums exactly. P is bounded, so the harmonic transfer maps are analytic at small profile amplitudes; a nonzero mixed Taylor coefficient is a rigorous obstruction to closedness in this finite-profile family. It is not a claim about a gauge anomaly or a nonzero full Ward curvature; the complete source functional has its additional bulk term.

## Exact Fourier-return replay

```javascript
const addV=(a,b)=>a.map((x,i)=>x+b[i]),neg=x=>x.map(a=>-a), permutations=x=>x.length?x.flatMap((v,i)=>permutations(x.filter((_,j)=>i!==j)).map(a=>[v,...a])):[[]];
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a, rat=(a,b=1n)=>{let g=gcd(a,b);return [a/g,b/g]}, add=([a,b],[c,d])=>rat(a*d+b*c,b*d);
const mat=(v,cut)=>{let a=Array.from({length:4},()=>[0n,0n,0n,0n]);for(let i=0;i<2;i++)for(let j=0;j<4;j++){const b=1<<i;if(Boolean(j&b)===cut)a[j^b][j]+=BigInt(v[i]*(i===1&&(j&1)?-1:1));}return a;};
const mm=(a,b)=>a.map(r=>b[0].map((_,j)=>r.reduce((s,x,k)=>s+x*b[k][j],0n))), Id=Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>i===j?1n:0n));
const str=a=>a[0][0]-a[1][1]-a[2][2]+a[3][3];
function response(base,g,f){
 let vals=Array.from({length:5},()=>[0n,1n]);if([...base,g,f].reduce(addV).some(Boolean))return vals;
 const vertices=[...base.map(k=>({k,pol:[0,1]})),{k:g,pol:[g[0],2*g[1]]}];
 for(const order of permutations(vertices))for(let cut=0;cut<=4;cut++){
  let k=[0,0];for(let j=cut;j<4;j++)k=addV(k,neg(order[j].k));
  let X=Id,den=2n; const prop=()=>{let d=k[0]**2+k[1]**2;if(!d){X=mat([0,0],true);return;}den*=BigInt(d);X=mm(mat([2*k[0],k[1]],true),X);};
  for(let j=3;j>=cut;j--){prop();X=mm(mat(order[j].pol,false),X);k=addV(k,order[j].k);}
  for(let j=cut-1;j>=0;j--){X=mm(mat(order[j].pol,false),X);k=addV(k,order[j].k);prop();}
  vals[cut]=add(vals[cut],rat(str(X),den));
 }return vals;
}
const p=[1,0],q=[0,1],ks=[[-1,-1],[-1,0],[1,0]];
const left=response(ks,p,q),right=response(ks,q,p);
if(left.map(f=>f.join("/")).join(",")!=="-21/10,-3/10,0/1,-3/10,-21/10"||right.some(v=>v[0]))throw Error("bad complex replay");
let real=[0n,1n];
for(let mask=0;mask<32;mask++){let signs=Array.from({length:5},(_,i)=>mask&(1<<i)?-1:1);let [g,h,...v]=[p,q,...ks].map((k,i)=>k.map(x=>x*signs[i]));if([g,h,...v].reduce(addV).some(Boolean))continue;
const l=response(v,g,h),r=response(v,h,g);for(let i=0;i<5;i++){real=add(real,rat(BigInt(signs[0])*l[i][0],32n*l[i][1]));real=add(real,rat(-BigInt(signs[0])*r[i][0],32n*r[i][1]));}}
if(real.join("/")!=="-3/8")throw Error("bad real replay");
const charges=[-9,-5,-1,7,8].map(BigInt),mom=n=>charges.reduce((s,x)=>s+x**BigInt(n),0n);
if(mom(1)!==0n||mom(3)!==0n||mom(5)!==-12600n)throw Error("bad charge fixture");

console.log(JSON.stringify({left:left.map(x=>x.join('/')),right:right.map(x=>x.join('/')),real:real.join('/'),q5:String(mom(5))}));
```
