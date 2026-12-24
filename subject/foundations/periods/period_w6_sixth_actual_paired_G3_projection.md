# Sixth fixed W6 endpoint: actual paired G3 channel and a finite residue certificate

> **Direct cross-check reconciled (2026-12-21).** The temporary discrepancy came from a missing multiplicity in the independent sixth-specialization adapter. Restoring it exactly reproduces the original complete sixth projection. See [the reconciled moving-letter replay and the independent seventh projection](period_w6_sixth_replacement_and_seventh_fixed_word_projection.md). The rational forest residues were unaffected.

Scope: actual frozen W6 signed numerator on the same pinned outside slice as the preceding fifth/sixth notes; x=t02, y=t12, z=t23, t=t03, u=t34, v=t04 are integrated, t01=1 and the other fixed resistances equal 1 except t06=2. This treats the sum of the G3g and G3b channels exactly, not the sum with G1 and G2. Numerical arithmetic independence is not asserted.

## Exact pairing of the two actual G3 coefficients

Fix positive v. Write d=20+12v, h=2v, j=13+6v, G=g=18v+du, b=G+h, T=L=b+dt, W=Tz+Gt, V=Ty+W+J, J=(hG+jT)/d. The third-stage log coefficient G3 evaluates the W primitive at W=Gt. Its t-residue at T=0, as a rational one-form in u, has poles only G=0 or b=0: denominators are powers of T,t,Gt and outside units, and t at T=0 is −b/d. This is the same actual coefficient used in the fixed fifth endpoint note.

At u→∞ set T=uτ, t=uτ_t, W=u²ω, V=u²χ, x=uX. Then G/u, t/u at T=0, and W0/u² at T=0 have nonzero limits. The transformed U has weight u³ since TU=−W²+(W+ht)V+xTV, with nonzero leading polynomial. Physical x,y,z,t are all O(u), their joint measure scales u⁴, and the full six-forest product has order ≤u¹⁷. To see the degree, all five x,y,z,t,u large edges must retain at least two in any tree to connect vertices 2 and 3; each forest numerator term corresponds to a tree extending its mandatory wedge edges, so at most three of these five occur in its cotree. The (12,02) wedge excludes x,y and needs another retained edge from the three incident at vertex3, hence contributes degree ≤2. Therefore the t-residue scales at most u^(34+4−42)=u^-4. This is a coefficient valuation: scaled local divisors are nonzero polynomials, and the G3 lower endpoint has nonzero leading W0/u² and t/u at T=0, so no omitted scalar vanishing alters the bound.

Consequently on the u-line the two residues are negatives. If ρ(v) is the residue at g=0, the b residue is −ρ(v), and the whole weight-three G3 contribution after the actual fixed fifth integration is
  ρ(v) KΔ(η),  η=j/h,
  KΔ(η)=∫_(ξ=9)^∞ Li₂[−ξ²/((1+η)ξ+η)] [dlog ξ−dlog(ξ+1)].
The higher u poles lower weight by IBP. The fully folded fourth weight-two G3 kernel is a single Li₂ (not one where omitted log squares return at fifth/sixth weight). The paired integral is now ordinary, not a finite part; all real physical η>3 give KΔ<0. As η→∞, KΔ=−log(η)/η+O(1/η): on 9≤ξ≤η replace Li₂(−x) by −x+O(x²), x=(ξ/η)/(1+1/η+1/ξ), so the main term integrates as −η^-1 log((η+1)/10); the ξ>η tail is O(η^-1) via Li₂ inversion. This also proves absolute convergence of the following outer paired unit integral.

## Exact fixed sixth coproduct of the paired unit kernel

Let ℓ=−9/10, and HΔ=∫_(∞)^3 KΔ(η)dlog(η−ℓ). As in period_w6_sixth_unit_kernel_outer_boundary_coproduct.md, the log13 component of δ_(3,1) is KΔ(3)−KΔ(ℓ)−JΔ; prime 13 is supported only by the boundary pair (3,ℓ) among sixth letters. The extra internal cut is essential. For the first two terms set q=9/ξ; the paired measure with reversed endpoints is dq/(q+9) over (0,1), so the only change to the boundary word table of that note is to append −9 rather than 0.

For the third term set κ=9, s=−κ(1+η)/η. The quotient of the cut Li₂ discontinuity equals the logarithm of its argument and is integrated only from ξ=κ to ξ_*=−η/(1+η), as in the unit-G3g proof. In q it gives
  MΔ(s)=∫_(1)^s [log q+log(q−s)−log(κ(κ+s))] dlog(q+κ).
With r=(q+κ)/(s+κ) and r₀=(κ+1)/(κ+s), the moving-log part is −ζ₂+Li₂(r₀)+log κ log r₀ modulo torsion/lower boundary factors. The remaining part is I(1;0,−κ;s). Indeed the integral of log(1−r)−log(1−r₀) from r₀ to 1 with measure dr/r is −ζ₂+Li₂(r₀)+log(1−r₀)log r₀, and the split constant log[(1−s)/(κ(κ+s))] combines with the last product to give log κ log r₀. The nonconstant weight-two words modulo constant products are thus (0,−9),(1,−9),(−9,−9) with coefficients +1,+1,−1. Append the differential dlog(s−1)−dlog(s+9), integrating between s=1 and s=−12, to recover JΔ. The exact rational checker below gives KΔ(3),KΔ(ℓ),JΔ coefficients 6,0,4 on the projection (2∧13)⊗2. Hence the signed boundary cut of HΔ is exactly 2.

Finally the actual rational form ρ(v)dv has sole possible finite poles 0 and d=0 with opposite residues (decay O(v^-3), proof in the earlier unit-kernel note). Its weight-four contribution in this *paired G3 family* is therefore −R HΔ, where R=Res_(v=0)ρ(v), so the displayed projected actual coefficient is **−2R**, not the prior unit-only coefficient and not the whole six-variable slice.

Exact paired word checker; set text=console.log in a clean JS runtime.
```javascript


const ab=x=>x<0n?-x:x,g=(a,b)=>b?g(b,a%b):ab(a), f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b}let d=g(a,b);return[a/d,b/d]},add=([a,b],[c,d])=>f(a*d+c*b,b*d),sub=([a,b],[c,d])=>f(a*d-c*b,b*d),div=([a,b],[c,d])=>f(a*d,b*c);
const eq=(a,b)=>a[0]===b[0]&&a[1]===b[1], zero=f(0),one=f(1), nb=f(-9),nf=f(-18,19),nc=f(-189,19);
function vp([a,b]){let V=new Map();for(let [k,s] of [[a,1],[b,-1]]){
 let n=ab(k);if(!n)throw Error('zero factor');for(let p=2n;p*p<=n;p++)while(n%p===0n){V.set(Number(p),(V.get(Number(p))??0)+s);n/=p;}
 if(n>1n)V.set(Number(n),(V.get(Number(n))??0)+s);}
 return [...V].filter(([,e])=>e);}
function H(x){let B=new Map();if(!x[1]||eq(x,zero)||eq(x,one))return B;
 for(let [p,a] of vp(sub(one,x)))for(let [q,b]of vp(x))if(p!==q){let L=p<q?[p,q]:[q,p],k=L.join(',');B.set(k,(B.get(k)??0)+(p<q?-1:1)*a*b);}return B;}
function two(A,u,v,B){if(eq(A,B)||eq(u,v))return new Map();
 let P=H(div(sub(A,v),sub(u,v))),Q=H(div(sub(B,v),sub(u,v)));for(let[k,z]of Q)P.set(k,(P.get(k)??0)-z);return P;}
function oneI(A,u,B){if(eq(A,B))return [];let p=sub(B,u),q=sub(A,u);return vp(div(eq(p,zero)?one:p,eq(q,zero)?one:q));}
function co(A,U,B){
 let J=new Map(),Q=[A,...U,B];
 function addT(W,L,s){for(let [k,a]of W)for(let [p,b]of L)J.set(k+'|'+p,(J.get(k+'|'+p)??0)+s*a*b);}
 for(let i=1;i<=3;i++){let z=U.filter((_,j)=>j!==i-1);addT(two(A,...z,B),oneI(Q[i-1],Q[i],Q[i+1]),1);}
 addT(two(Q[1],Q[2],Q[3],B),oneI(A,Q[1],B),-1);
 addT(two(A,Q[1],Q[2],Q[3]),oneI(A,Q[3],B),-1);
 return J;}

function part(nb,nf,nc){let R=new Map();for(let x of [zero,nc])for(let [y,e]of [[nb,1],[nf,1],[zero,-1],[nc,-1]])for(let [k,z]of co(zero,[y,x,nb],one))R.set(k,(R.get(k)??0)+e*z);return R;}

let A=part(f(-9),f(-3),f(-12)),B=part(f(-9),f(10),one),J=new Map();
for(let [u,v,c]of [[zero,nb,1],[one,nb,1],[nb,nb,-1]])for(let [a,d]of [[one,1],[nb,-1]])
 for(let [k,z]of co(one,[u,v,a],f(-12)))J.set(k,(J.get(k)??0)+z*c*d);
let keys=[...new Set([...A.keys(),...B.keys(),...J.keys()])];
let rows=keys.map(k=>[k,A.get(k)??0,B.get(k)??0,J.get(k)??0]).filter(([,a,b,c])=>a||b||c).map(([k,a,b,c])=>[k,a,b,c,a-b-c]);
text({rows,projection:rows.find(r=>r[0]==='2,13|2')});


```

## Actual sixth residue (completed)

Using the exact nested forest residue formula, evaluating v=1,...,22 over F_65521 gives the deterministic records below. For the previously proved denominator bound write P(v)=ρ(v)v^12(20+12v)^11, degree≤20. Every cut is regular: v,d,h and comparison d+18v, −d−20v are field units, the binomial indices are bounded by 80, all simple integer primitive denominators have absolute value below 50, and the forest block bounds of the prior notes apply independent of v. The solver also asserts the primitive exponents are strictly negative on all contributing summands. The characteristic-zero polynomial identity therefore reduces to this exact interpolation. The two shifted grids 1..21 and 2..22 reconstruct identical P and both agree off-grid, and opposite simple residues at 0 and d=0 verify the infinity check. Explicit results:
```
{"p":65521,"q":[0,0,0,0,0,0,0,0,31576,7448,10208,50958,1381,44751,14781,20498,6002,56600,62308,41575,17480],"R":37355,"Rb":28166,"W":[57299,1953,63093,2832,4893,7961,59643,60449,25557,64423,33308,3317,20121,6480,13820,1372,43902,57176,21552,34940,43921],"unit_g_only_projection":36756,"offGridNormalized":32906}
paired actual projection −2R = 56332 mod 65521
```
Nonzero reduction proves nonzero rational coefficient. Separately, directly re-expanding the streamed same exact t integrand about G=−h, not deducing it from g=0, returned at v=1 and 2 the b-residues 56973 and 28651. They are respectively the negatives of 8548 and 36870 modulo 65521, independently checking the G3 pairing locally.

Cut records:
```json
[{"cut":1,"done":true,"elapsed":12973,"nnz":115514,"pairsN":57628419,"at50":8133,"res":8548},{"cut":2,"done":true,"elapsed":12790,"nnz":115517,"pairsN":57628419,"at50":19059,"res":36870},{"cut":3,"done":true,"elapsed":12928,"nnz":115517,"pairsN":57628419,"at50":51501,"res":38299},{"cut":4,"done":true,"elapsed":12671,"nnz":115516,"pairsN":57628419,"at50":44662,"res":1918},{"cut":5,"done":true,"elapsed":13497,"nnz":115515,"pairsN":57617301,"at50":23713,"res":48165},{"cut":6,"done":true,"elapsed":12678,"nnz":115516,"pairsN":57628419,"at50":43758,"res":5568},{"cut":7,"done":true,"elapsed":12703,"nnz":115517,"pairsN":57628419,"at50":36233,"res":54517},{"cut":8,"done":true,"elapsed":12562,"nnz":115514,"pairsN":57628419,"at50":36244,"res":9059},{"cut":9,"done":true,"elapsed":13220,"nnz":115515,"pairsN":57628419,"at50":6775,"res":62201},{"cut":10,"done":true,"elapsed":13045,"nnz":115514,"pairsN":57628419,"at50":19710,"res":4352},{"cut":11,"done":true,"elapsed":12457,"nnz":115515,"pairsN":57617781,"at50":2426,"res":43989},{"cut":12,"done":true,"elapsed":12199,"nnz":115514,"pairsN":57621472,"at50":32491,"res":36295},{"cut":13,"done":true,"elapsed":12181,"nnz":115516,"pairsN":57628419,"at50":48993,"res":56859},{"cut":14,"done":true,"elapsed":12174,"nnz":115515,"pairsN":57628419,"at50":34670,"res":27085},{"cut":15,"done":true,"elapsed":12388,"nnz":115515,"pairsN":57628419,"at50":63388,"res":49047},{"cut":16,"done":true,"elapsed":12173,"nnz":115517,"pairsN":57628419,"at50":32972,"res":42685},{"cut":17,"done":true,"elapsed":12178,"nnz":115516,"pairsN":57628419,"at50":44830,"res":16475},{"cut":18,"done":true,"elapsed":12156,"nnz":115514,"pairsN":57628419,"at50":49621,"res":44508},{"cut":19,"done":true,"elapsed":12504,"nnz":115516,"pairsN":57616156,"at50":3967,"res":25447},{"cut":20,"done":true,"elapsed":12355,"nnz":115515,"pairsN":57628419,"at50":8976,"res":20777},{"cut":21,"done":true,"elapsed":12876,"nnz":115517,"pairsN":57628419,"at50":15738,"res":35173},{"cut":22,"done":true,"elapsed":13118,"nnz":115515,"pairsN":57628419,"at50":43684,"res":234}]
```
General cut solver (plain JS; construct new Function('cut',source) or replace the final return and pin cut; set per-cut checked time limit higher on slower hosts, then require done=true):
```javascript


const gg=(a,b)=>{a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a};
const F=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);if(b<0n){a=-a;b=-b;}let g=gg(a,b);return [a/g,b/g]};
const Z=F(0),O=F(1),B=(x,y)=>x[0]*y[1]<y[0]*x[1],add=(x,y)=>F(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),sub=(x,y)=>F(x[0]*y[1]-y[0]*x[1],x[1]*y[1]),mul=(x,y)=>F(x[0]*y[0],x[1]*y[1]),div=(x,y)=>F(x[0]*y[1],x[1]*y[0]),pow=(x,n)=>F(x[0]**BigInt(n),x[1]**BigInt(n));

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]];
const C=Array.from({length:6},(_,i)=>E.map((_,j)=>j===6+i||j===i?1:j===(i+1)%6?-1:0)); // spokes rows from hub around rim and back
const sp=[-16,1,2,3,5,3,2],sm=[-1,0,0,0,1,0,0];
const t=E.map((_,j)=>F(j===5?2:1)); // t06=2, others fixed 1 except x=t02
function det(M){let d=O;for(let i=0;i<M.length;i++){let j=i;while(j<M.length&&!M[j][i][0])j++;if(j===M.length)return Z;if(j!==i){[M[j],M[i]]=[M[i],M[j]];d=mul(d,F(-1));}let q=M[i][i];d=mul(d,q);for(let j=i+1;j<M.length;j++)if(M[j][i][0]){let q1=div(M[j][i],q);for(let k=i+1;k<M.length;k++)M[j][k]=sub(M[j][k],mul(q1,M[i][k]));}}return d;}
function U(x){t[1]=x;return det(C.map(a=>C.map(b=>t.reduce((s,r,k)=>add(s,mul(r,F(a[k]*b[k]))),Z))));}
let WWARR=U(Z),BB=sub(U(O),WWARR);
function R(x){t[1]=x;let G=Array.from({length:6},()=>Array(8).fill(Z));
for(let j=0;j<E.length;j++){let [a,b]=E[j],d=div(O,t[j]);for(let[u,l]of [[a,1],[b,-1]])if(u)for(let[v,k]of [[a,1],[b,-1]])if(v)G[u-1][v-1]=add(G[u-1][v-1],mul(d,F(l*k)));}
for(let i=0;i<6;i++){G[i][6]=F(sp[i+1]);G[i][7]=F(sm[i+1]);}
for(let i=0;i<6;i++){let q=G[i][i];for(let k=i;k<8;k++)G[i][k]=div(G[i][k],q);for(let j=0;j<6;j++)if(j!==i){let a=G[j][i];for(let k=i;k<8;k++)G[j][k]=sub(G[j][k],mul(a,G[i][k]));}}
let P=[[Z,Z],...G.map(a=>a.slice(6))], Y=E.map(([i,j],k)=>[0,1].map(s=>div(sub(P[i][s],P[j][s]),t[k])));
return det([0,1].flatMap(s=>C.map(r=>[...r.slice(1).map((c,j)=>mul(F(c),Y[j+1][s])),s?F(r[3]):Z])));
}
function val(th){let x=div(mul(WWARR,th),mul(BB,sub(O,th)));return div(R(x),sub(O,th));}

const vv=[1,2,3,4,5,6],vvs=E.map(([a,b])=>vv.map(x=>Number(x===a)-Number(x===b))), SP=sp.slice(1),SM=sm.slice(1), idx=E.map((_,j)=>j);
const choose=(A,n)=>n?A.flatMap((a,j)=>choose(A.slice(j+1),n-1).map(B=>[a,...B])):[[]];
function idet(A){let z=0;function d(j,m,p,s){if(j===A.length){z+=p*s;return;}for(let k=0;k<A.length;k++)if(!(m>>k&1)&&A[j][k]){let n=0;for(let q=k+1;q<A.length;q++)n+=m>>q&1;d(j+1,m|(1<<k),p*A[j][k],n%2?-s:s);}}d(0,0,1,1);return z;}

const pairs=[[6,1],[7,2],[10,4],[11,5],[8,9]], b=(n,k)=>{if(k<0||k>n)return 0n;let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;};
const facts=[1n];for(let j=1;j<=50;j++)facts.push(facts.at(-1)*BigInt(j));
const key=(x,u,w)=>4096*x+64*u+w;
function addM(R,k,v){if(v)R.set(k,(R.get(k)??0n)+v);}
const Y=[[0,1,0,-53n],[0,1,1,-1n],[1,1,0,1n]].map(([u,_,w,v])=>[u,w,v]), ZS=[[0,0,-50n],[0,1,1n]];
function forest(ef,Q){let R=new Map(),n=6-ef.length;
for(let S of choose(idx.filter(x=>!ef.includes(x)),n)){
 let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;let B=a*idet([...V,...Q]);if(!B)continue;
 let T=idx.filter(j=>!S.includes(j)&&!ef.includes(j)),x=Number(T.includes(1)),py=Number(T.includes(6)),pz=Number(T.includes(7)),w=BigInt(B)*(T.includes(5)?2n:1n)*84n**BigInt(2-py-pz);
 for(let [u,y,b] of py?Y:[[0,0,1n]])for(let [_,z,c] of pz?ZS:[[0,0,1n]])addM(R,key(x,u,y+z),w*b*c); }
return [...R].filter(([,z])=>z);}
function mulZ(A,B){let M0=new Map();for(let[k,a]of A)for(let[j,b]of B)addM(M0,j+k,a*b);return [...M0].filter(([,z])=>z);}


const prime=65521, mod=x=>{let y=x%prime;return y<0?y+prime:y}, mulm=(a,b)=>a*b%prime, mm=(...a)=>a.reduce(mulm,1), inv=Array(prime).fill(0);inv[1]=1;for(let i=2;i<prime;i++)inv[i]=mod(-Math.floor(prime/i)*inv[prime%i]);
function pw(a,n){a=mod(a);if(n<0){if(!a)throw Error('pole');a=inv[a];n=-n;}let z=1;while(n){if(n&1)z=mulm(z,a);a=mulm(a,a);n>>=1;}return z;}
const BN=Array.from({length:80},(_,i)=>Array.from({length:i+1},(_,j)=>0));for(let n=0;n<80;n++){BN[n][0]=1;for(let k=1;k<=n;k++)BN[n][k]=mod((BN[n-1]?.[k]??0)+BN[n-1][k-1]);}
const bi=(n,j)=>n>=0?(BN[n]?.[j]??0):mod((j%2?-1:1)*BN[-n+j-1][j]);const fac=Array.from({length:40},()=>1);for(let j=1;j<40;j++)fac[j]=mulm(fac[j-1],j);
function addN(M,k,v){if(v)M.set(k,mod((M.get(k)||0)+v));}
function times(A,B){let R=new Map();for(let [i,a]of A)for(let [j,b]of B)addN(R,i+j,mulm(a,b));return [...R].filter(e=>e[1]);}

function rawU(ef,Q){let M=new Map();for(let S of choose(idx.filter(x=>!ef.includes(x)),6-ef.length)){
 let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;
 let b0=a*idet([...V,...Q]);if(!b0)continue;
 let T=idx.filter(e=>!S.includes(e)&&!ef.includes(e)), code=Number(T.includes(1))+2*Number(T.includes(6))+4*Number(T.includes(7))+8*Number(T.includes(2))+16*Number(T.includes(8));addN(M,code,mod(b0*(T.includes(5)?2:1)*(T.includes(3)?cut:1)));}
return [...M].filter(z=>z[1]);}
let FSH=[...pairs.map(a=>rawU(a,[SP,SM])),rawU([3],[SP])],d=20+12*cut,h=2*cut,jj=13+6*cut;
const X=2**24,UU=2**18,W=2**12,T=64,G=1, id=inv[d];
let tv=[[T,id],[G,mod(-id)],[0,mod(-h*id)]],uv=[[G,id],[0,mod(-18*cut*id)]],
 yw=[[UU,1],[W,prime-1],[G,mod(-h*id)],[T,mod(-jj*id)]],
 zw=[[W,1],[T+G,mod(-id)],[2*G,id],[G,mod(h*id)]];
function lift(P){let R=new Map();for(let [b,c]of P){
 let [x,y,z,t,u]=[1,2,4,8,16].map(k=>Number(Boolean(k&b)));
 let A=[[x*X+(2-y-z)*T,c]];
 if(y)A=times(A,yw);if(z)A=times(A,zw);if(t)A=times(A,tv);if(u)A=times(A,uv);for(let [j,v]of A)addN(R,j,v);}
 return [...R].filter(z=>z[1]);}
let Fs=FSH.map(lift),FF=Fs.reduce(times);
function bits(k){return [Math.floor(k/X),Math.floor(k/UU)%64,Math.floor(k/W)%64,Math.floor(k/T)%64,k%64];}

const PW=49,PK=PW*PW, SZ=21*PK;
let blocks=Array.from({length:6},()=>Array.from({length:6},()=>[]));for(let [k,v]of FF){let[n,m,w,p,q]=bits(k);blocks[n][m].push([w*PK+p*PW+q,v]);}
let mom=Array.from({length:11},(_,n)=>mm(cut,fac[n],fac[12-n],inv[11],inv[fac[13]]));
const lookup=a=>Array.from({length:241},(_,i)=>pw(a,i-120)), ds=lookup(d), gs=lookup(d+18*cut), ts=lookup(-d-20*cut), hs=lookup(h), nhs=lookup(-h);let U16=new Uint16Array(SZ),res=0,at50=0,nnz=0,pairsN=0,now=Date.now(),limit=26000,done=true;
outer:for(let n=0;n<=10;n++)for(let m=0;m<=n;m++){
 if(Date.now()-now>limit){done=false;break outer;}
 U16.fill(0);
 for(let i=Math.max(0,n-5);i<=Math.min(5,n);i++)for(let j=Math.max(0,m-5);j<=Math.min(5,m);j++){
  let L=blocks[i][j],R=blocks[n-i][m-j];if(6*i+j>6*(n-i)+m-j)continue;
  let f=L===R?1:2;pairsN+=L.length*R.length;
  for(let[x,a]of L)for(let[y,b]of R){
   let k=x+y;U16[k]=(U16[k]+f*a*b)%prime;
  }
 }
 const qc=Array.from({length:21},(_,k)=>{let q=0;for(let u=0;u<=n-m;u++){let e=k+u-25+2*m;if(e!==0)q=mod(q+mm(bi(n-m,u),hs[n-m-u+120],inv[mod(e)],gs[e+120]));}return q;});
 for(let v=0;v<SZ;v++)if(U16[v]){
  let k=Math.floor(v/PK),p=Math.floor(v/PW)%PW,q=v%PW,ell=12+n-p;if(ell<0)continue;
  let w=n+m+k-25;if(w>=0)throw Error('star support');
  let c0=mm(U16[v],mom[n],mod(n%2?1:-1),bi(12-m,n-m),ds[-w-1+120],bi(w,ell)), t2=mod(w-ell);
  // sign from G3=-V times L sign (-1)^n; included via n parity above
  let at=mm(qc[k],gs[q+120],ts[w-ell+120]),z=0;
  for(let u=0;u<=n-m;u++){
   let e=k+u-25+2*m,s=-1-q-e;
   if(e>=0)throw Error('primitive e');
   let c=mm(bi(n-m,u),hs[n-m-u+120],inv[mod(e)]);
   
   if(s>=0)z=mod(z+mm(c,bi(w-ell,s),nhs[w-ell-s+120],s%2?prime-1:1));
  }
  at50=mod(at50+mm(c0,at));res=mod(res+mm(c0,z,id));nnz++;
 }
}
return {cut,done,elapsed:Date.now()-now,nnz,pairsN,at50,res};

```
Independent simple b-residue replay is the same cut solver with resB accumulator initialized at zero, zB per square monomial initialized zero, and at each term of the finite u loop with exponent e, insert:
```javascript
const sb = -1-w+ell;
if (sb >= 0) zB=mod(zB+mm(c,bi(q+e,sb),nhs[q+e-sb+120],(w-ell)%2?prime-1:1));
// after that loop, for the same square monomial:
resB=mod(resB+mm(c0,zB,id));
```
Here (-G-h)^(w-ell) contributes (-1)^(w-ell) times its B=G+h pure power, and the expansion of G^(q+e) about B=0 supplies the binomial coefficient. Check both cut outputs above.

Standalone modular interpolation and residue extractor (new Function('A',source); A is the list of [cut,res] pairs):
```javascript

const p=65521,M=x=>(x%p+p)%p,P=(a,n)=>{if(n<0)return P(P(a,p-2),-n);let z=1;for(a=M(a);n;n>>=1,a=M(a*a))if(n&1)z=M(z*a);return z;};
const B=(n,k)=>{let a=1;for(let i=1;i<=k;i++)a=M(a*(n-i+1)*P(i,-1));return a;};
const y=([x,r])=>M(M(r*P(x,12))*P(20+12*x,11));
const evalp=(q,x)=>q.reduceRight((s,a)=>M(s*x+a),0);
const mul1=(a,x)=>{let b=Array(a.length+1).fill(0);for(let i=0;i<a.length;i++){b[i]=M(b[i]-a[i]*x);b[i+1]=M(b[i+1]+a[i]);}return b;};
const x0=0,x1=M(-20*P(12,-1));
function local(q,c,k,s,n,b){
 let z=0;
 for(let i=0;i<=k;i++){
   let h=0;for(let j=i;j<q.length;j++)h=M(h+M(q[j]*B(j,i))*P(c,j-i));
   z=M(z+M(h*B(n+k-i-1,k-i))*P(M(-b*P(s,-1)),k-i));
 }
 return M(z*P(s,-n));
}
function interp(A){let q=Array(A.length).fill(0);for(let i=0;i<A.length;i++){
 let f=[1],den=1;for(let j=0;j<A.length;j++)if(j!==i){f=mul1(f,A[j][0]);den=M(den*(A[i][0]-A[j][0]));}
 let a=M(y(A[i])*P(den,-1));for(let k=0;k<q.length;k++)q[k]=M(q[k]+a*f[k]);
 }return q;
}
if(A.length!==22)throw Error('need 22 cuts');
const q=interp(A.slice(0,21)),q2=interp(A.slice(1)),R=local(q,x0,11,20,11,12),Rb=M(P(12,-11)*local(q,x1,10,x1,12,1));
if(q.some((x,i)=>x!==q2[i])||evalp(q,A[21][0])!==y(A[21])||M(R+Rb))throw Error('residue check failed');
let W=A.slice(0,21).map(([x],i)=>local(interp(A.slice(0,21).map(([x],j)=>[x,Number(i===j)])),0,11,20,11,12));
if(M(W.reduce((s,w,i)=>M(s+w*A[i][1]),0))!==R)throw Error('linear weights');
return {p,q,R,Rb,W,unit_g_only_projection: M(8*R),offGridNormalized:y(A[21])};

```

A clean replay of all 22 cuts reproduced both the inner anchors and the outer residues.
