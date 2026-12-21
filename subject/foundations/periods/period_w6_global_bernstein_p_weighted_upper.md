# Sharp global toric Bernstein cap on the unretained Y₃₅ factor

Scope: all W5 minimum-tree toric charts in the frozen positive W6 coefficient. The exact chart sum with universal p weighting was already certified in the second section below. Here only one unretained forest factor is scanned; no new signed chart integral is computed. Replacing its old uniform sign-mass cap 129 by a sharp chart-uniform cap 93 gives

**M ≤ 100069482956764199755799677/10^20 < 1.000695·10^6.**

This is a rigorous upper bound on all of M, not a value or scale estimate.

## Finite exact scan and reflection

Let Y₃₅ denote the numerator of the sheared plus current along rim35, a 66-term homogeneous squarefree degree-five resistance polynomial. Normalize by the chosen cotree μ and strip its own componentwise toric minimum as in the signed chart upper. The normalized-and-stripped factor has no p dependence. The additive chart coordinates of a cotree support monomial are its membership bits in the five tree edges and its intersection sizes with the four fundamental path-prefix edge sets. Subtraction of μ is a common translation and can be skipped before stripping the coordinatewise minimum; it leaves exactly the same residual exponents. Reflection of H exchanges rim3 and rim5, hence reverses Y₃₅'s orientation and permutes chart coordinates and supports. Its absolute Bernstein bound is consequently invariant under reflection. There is no fixed ordered chart. Scan the 7260 reflection representatives and retain the maximal proven range.

For a polynomial coefficient array and coordinate of degree d, apply the standard signed component transform to Bernstein coefficients, b_j=Σ_(e≤j) a_e binom(j,e)/binom(d,e). The residual degrees are at most one in the five tree fractions and at most (4,3,2,1) in successive ratios, since every support is a size-five cotree with at least k prefix edges. The ratio transform common integer denominators are 12,3,2,1 at most. Thus all arithmetic in the scan remains exact small integers: the initial coefficient ℓ¹ norm is 258, and each scaled Bernstein linear operation has nonnegative entries bounded by its scale, so intermediate absolute coefficients are at most 258·72 and all products/sums far below 2^53. The checker may therefore use binary64 storage for these integers with no rounding dependence. Suprema are certified by the convex hull property of the Bernstein basis, with stored rational scale for exact comparison.

The full scanned maximum is **744/8=93**, attained among the Bernstein control values of the star tree with increasing chord order (23,12,35,56,61), edge indices (6,5,7,8,9). The exact maximal absolute cube-corner value of that same polynomial is also 744/8, so 93 is the actual sharp uniform cap for this factor over chart interiors and their closures, not only a control-point overestimate. The scan completed all 7260 representatives in 14,940 ms under an 18-second checked cap; 1512 representatives have Bernstein upper exactly 93. No new network solves.

In the previous exact global p-weighted sum, the squared universal envelope was [129 H₁(p)H₂(p)]², with H₁,H₂ the independently certified wedge envelopes. The proof here replaces *only* the constant 129. Consequently multiply its entire directed upper certificate by (93/129)²=(31/43)² and round upward; this gives the headline result. It does not use any local chart-specific wedge hull, and it is not a rerun of the signed weighted global integral.

Exact standalone Bernstein scan (set text=console.log), including cap:
```javascript
const E=[[0,1],[0,2],[0,3],[0,5],[0,6],[1,2],[2,3],[3,5],[5,6],[6,1]],V=[1,2,3,5,6],inc=E.map(([a,b])=>V.map(j=>(j===a?1:0)-(j===b?1:0))),P=[1,2,3,3,2],M0=[0,0,1,0,0],M1=[0,0,0,1,0];
function det(C){let z=0;function r(i,m,p,s){if(i===C.length){z+=p*s;return;}for(let j=0;j<C.length;j++)if(!(m>>j&1)&&C[i][j]){let n=0;for(let k=j+1;k<C.length;k++)n+=m>>k&1;r(i+1,m|(1<<j),p*C[i][j],n%2?-s:s);}}r(0,0,1,1);return z;}
const comb=(a,k)=>!k?[[]]:a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(y=>[x,...y]));
let idx=E.map((_,i)=>i);
function br(e,f){return comb(idx.filter(i=>i!==e&&i!==f),3).map(I=>{let W=I.map(i=>inc[i]),u=det([...W,inc[e],inc[f]]);return [I,[u*det([...W,P,M0]),u*det([...W,P,M1])]];}).filter(([,p])=>p.some(x=>x));}
function flow(e){return comb(idx.filter(i=>i!==e),4).map(I=>{let W=I.map(i=>inc[i]);return[I,det([...W,inc[e]])*det([...W,P])];}).filter(([,x])=>x);}
let B=[[5,1],[6,2],[8,3],[9,4]].map(ef=>br(...ef)),R=flow(7);
const ect=[[5,1],[6,2],[8,3],[9,4],[7]], m=0,r=7;
const mask=S=>S.reduce((a,j)=>a|(1<<j),0),full=(1<<10)-1;
let supports=[...B,R].map((z,k)=>z.map(([I,v])=>[full^mask([...I,...ect[k]]),v]));
let trees=comb(idx,5).filter(I=>det(I.map(i=>inc[i]))!==0);
function perm(ch,fn,p=[]){if(!ch.length){fn(p);return;}for(let j of ch)perm(ch.filter(k=>k!==j),fn,[...p,j]);}


const refl=[0,4,3,2,1,9,8,7,6,5], RM=m=>idx.reduce((z,e)=>z+((m>>e&1)?1<<refl[e]:0),0);
function rep(T,L){let S=mask(T),R=RM(S);if(S!==R)return S<R;for(let e of L)if(e!==refl[e])return e<refl[e];throw Error('fixed');}
const ys=supports[4],pop=Array.from({length:1024},(_,i)=>i.toString(2).replace(/0/g,'').length),lm=[1,1,2,3,12];
function bn(n,k){let z=1;for(let j=1;j<=k;j++)z=z*(n-j+1)/j;return z;}
const A=Array.from({length:5},(_,n)=>Array.from({length:n+1},(_,j)=>Array.from({length:j+1},(_,e)=>lm[n]*bn(j,e)/bn(n,e))));
function path(tree,x,g,before){if(x===g)return 0;for(let j of tree){let[a,b]=E[j];if(x!==a&&x!==b)continue;let v=x===a?b:a;if(v===before)continue;let z=path(tree,v,g,x);if(z!==null)return z|(1<<j);}return null;}
function bY(T,Ps){
 let rows=ys.map(([M,c])=>[T.map(e=>M>>e&1).concat(Ps.map(P=>pop[P&M])),c]);
 let m=Array(9).fill(10),M=Array(9).fill(0);
 for(let [a]of rows)for(let j=0;j<9;j++){let b=a[j];if(b<m[j])m[j]=b;if(b>M[j])M[j]=b;}
 let D=M.map((v,k)=>v-m[k]), st=[],N=1;
 for(let d of D){st.push(N);N*=d+1;}
 let V=new Float64Array(N),den=1;
 for(let [a,c]of rows){let j=0;for(let k=0;k<9;k++)j+=(a[k]-m[k])*st[k];V[j]+=c;}
 for(let k=0;k<9;k++){let d=D[k];if(!d)continue;den*=lm[d];let W=new Float64Array(N),b=st[k],wd=b*(d+1),C=A[d];
 for(let i=0;i<N;i+=wd)for(let j=0;j<b;j++)for(let h=0;h<=d;h++){let z=0;for(let e=0;e<=h;e++)z+=V[i+j+b*e]*C[h][e];W[i+j+b*h]=z;}V=W;}
 let n=0;for(let x of V)if(Math.abs(x)>n)n=Math.abs(x);if(!Number.isSafeInteger(n))throw Error('exactness');return[n,den,N];}
function run(TS,limit){let count=0,max=[0,1],hist={},start=Date.now(),timeout=false,amax;
 for(let T of TS){if(Date.now()-start>limit){timeout=true;break;}let S=mask(T),ch=idx.filter(i=>!(S>>i&1)),P=Object.fromEntries(ch.map(c=>[c,path(T,...E[c],-1)]));perm(ch,L=>{if(!rep(T,L))return;let ps=[],q=0;for(let k=0;k<4;k++){q|=(1<<L[k])|P[L[k]];ps.push(q);}let a=bY(T,ps);
 if(a[0]*max[1]>a[1]*max[0]){max=a;amax=[T,L];}let v=a[0]/a[1];hist[v]=(hist[v]??0)+1;count++;});}
 return {count,max,amax,hist,ms:Date.now()-start,timeout};}
const U=run(trees,18000);text(U);
```


## Exact universal p-dependent update

Scope: full positive W6 deletion period, especially retaining short-current normalization and using the same exchange-weighted toric denominator. This is a certified global upper, not computation of the physical value. The new bound is
**M ≤ 192537433909528621590503227/10^20 < 1.925375·10^6.**
It improves the uniform-p maximum upper 2.451525·10^6. No local finite-difference gain is extrapolated.

On every toric cube each normalized, monomial-stripped unretained factor has form A(x,p)=Σ a_M(p)x^M with all exponents M≥0. Every such monomial lies in [0,1], even on its closed boundary. Thus
|A|≤max(Σ max(a_M(p),0), Σ max(−a_M(p),0)).
This elementary interval bound retains signs *between* positive and negative groups and is strictly better than summing absolute coefficients across both signs. No chart interpolation is involved, and no cancellation between different chart integrals is assumed.

For unretained wedge W_(23,03), the exact forest coefficients from the five-factor formula have precisely one sign-crossing affine coefficient, endpoints (−8,+3); all remaining coefficients are nonpositive with endpoint sums (−51,−21). (Zeros at either endpoint are included.) Thus the universal envelope is
H₁(p)=max(59−41p, 51−30p).
The reflected wedge W_(56,05) has single crossing (−3,+8) with other coefficients nonnegative summing to (21,51), giving H₂(p)=H₁(1−p). For the sheared plus current Y_35, the positive and negative sign masses are both 129 exactly, so H₄=129 rather than its ℓ¹ 258. These integer summaries can be obtained directly from the small incidence determinant enumeration; they are independent of chart and unaffected by toric monomial stripping.
Instead of taking their common supremum, retain the exact function G(p)=(H₁H₂H₄)² in the moment cache. Its three pieces have rational breakpoints 3/11 and 8/11 and polynomial degree four; each moment ∫_0^1 p^j G(p)dp for j=0,…,4 is rational. The retained signed pair square coefficients c_C(p) are polynomials of degree at most four. Replace all cached signed ∫c_C by the exact signed ∫c_C G. Because the total pair square is nonnegative, multiplying its envelope by G before expanding is valid. A negative coefficient in this new cache is handled by the same outward lower scalar moments as before, so no coefficient-level positivity or triangle inequality is applied to the signed pair.

Only **1393** cached physical exponents survive, versus 1391 with the constant multiplier. The common exact p-weight denominator in the recorded run is 60020486680; all other tree and ratio products use the same exact 35 scalar moment enclosures and 116 prefix groups. The remaining multiplicative constant is 256 for |s|², rather than 256 times the former ℓ¹ product squared. All sums are signed BigInt scaled integers. Complete reflected chart count 7260, total signed terms 10,113,180, 2905 ms elapsed in the 11.5-second checked cap; no timeouts. Rounding upwards at denominator 10^20 gives the displayed number.

This is a sparse exact moment update using the stronger p-dependent **universal** sign envelopes. It does not assert that the more favorable chart-specific signed Bernstein line hulls can be extrapolated to every chart. No full period estimate or arithmetic claim follows.

Full standalone exact checker (set text=console.log):
```javascript
const E=[[0,1],[0,2],[0,3],[0,5],[0,6],[1,2],[2,3],[3,5],[5,6],[6,1]],V=[1,2,3,5,6],inc=E.map(([a,b])=>V.map(j=>(j===a?1:0)-(j===b?1:0))),P=[1,2,3,3,2],M0=[0,0,1,0,0],M1=[0,0,0,1,0];
function det(C){let z=0;function r(i,m,p,s){if(i===C.length){z+=p*s;return;}for(let j=0;j<C.length;j++)if(!(m>>j&1)&&C[i][j]){let n=0;for(let k=j+1;k<C.length;k++)n+=m>>k&1;r(i+1,m|(1<<j),p*C[i][j],n%2?-s:s);}}r(0,0,1,1);return z;}
const comb=(a,k)=>!k?[[]]:a.flatMap((x,i)=>comb(a.slice(i+1),k-1).map(y=>[x,...y]));
let idx=E.map((_,i)=>i);
function br(e,f){return comb(idx.filter(i=>i!==e&&i!==f),3).map(I=>{let W=I.map(i=>inc[i]),u=det([...W,inc[e],inc[f]]);return [I,[u*det([...W,P,M0]),u*det([...W,P,M1])]];}).filter(([,p])=>p.some(x=>x));}
function flow(e){return comb(idx.filter(i=>i!==e),4).map(I=>{let W=I.map(i=>inc[i]);return[I,det([...W,inc[e]])*det([...W,P])];}).filter(([,x])=>x);}
let B=[[5,1],[6,2],[8,3],[9,4]].map(ef=>br(...ef)),R=flow(7);
const ect=[[5,1],[6,2],[8,3],[9,4],[7]], m=0,r=7;
const mask=S=>S.reduce((a,j)=>a|(1<<j),0),full=(1<<10)-1;
let supports=[...B,R].map((z,k)=>z.map(([I,v])=>[full^mask([...I,...ect[k]]),v]));
let trees=comb(idx,5).filter(I=>det(I.map(i=>inc[i]))!==0);
function perm(ch,fn,p=[]){if(!ch.length){fn(p);return;}for(let j of ch)perm(ch.filter(k=>k!==j),fn,[...p,j]);}

function rep(tree,L){let ch=idx.filter(i=>!tree.includes(i));if(L.length!==5||L.some(i=>!ch.includes(i)))throw Error("chart");
function path(x,g,back){if(x===g)return [];for(let j of tree){let[a,b]=E[j];if(x!==a&&x!==b)continue;let y=x===a?b:a;if(y===back)continue;let p=path(y,g,x);if(p)return[j,...p];}return null;}
let paths=Object.fromEntries(ch.map(j=>[j,path(...E[j],-1)]));
let ex=idx.map(i=>Array.from({length:9},(_,k)=>k<5?Number(i===tree[k]):Number(L.slice(0,k-4).includes(i)||L.slice(0,k-4).some(c=>paths[c].includes(i)))));
let mu=Array.from({length:9},(_,k)=>ch.reduce((a,i)=>a+ex[i][k],0));
let base=mu.map((u,k)=>ex.reduce((a,x)=>a+x[k],-1)-2*u+ex[7][k]-ex[0][k]);
let A=supports.map(Z=>Z.map(([s,v])=>[mu.map((u,k)=>idx.reduce((a,i)=>a+((s>>i&1)?ex[i][k]:0),-u)),typeof v==="number"?[v,v]:v]));
let mins=A.map(Z=>mu.map((_,k)=>Math.min(...Z.map(([e])=>e[k]))));
let alpha=base.map((v,k)=>v+2*mins.reduce((s,z)=>s+z[k],0));
if(alpha.some(x=>x<0))throw Error("bad chart");
A=A.map((Z,j)=>Z.map(([e,[a,b]])=>[e.map((v,k)=>v-mins[j][k]),[a,b]]));
return {A,alpha,ex,mu,mins};}
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
let l=1n;for(let j=1n;j<=32n;j++)l=l*j/g(l,j);
let LCM=Array.from({length:33},(_,k)=>k?l/BigInt(k):0n),unit=l**10n;
const power=([a,b])=>[a,b-a], abs=([a,b])=>[Math.abs(a),Math.abs(b)];
function reg(Z,drop=false){return Z.map(([e,p])=>[e,power(drop?abs(p):p)]);}
function pm(a,b){let s=Array(a.length+b.length-1).fill(0);for(let j=0;j<a.length;j++)for(let k=0;k<b.length;k++)s[j+k]+=a[j]*b[k];return s;}
function pp(A,B){let M=new Map();for(let [e,v]of A)for(let [f,w]of B){let k=e.map((x,j)=>x+f[j]).join(','),p=pm(v,w),q=M.get(k);M.set(k,q?q.map((x,j)=>x+p[j]):p);}
return [...M].filter(([,p])=>p.some(x=>x)).map(([k,p])=>[k.split(',').map(Number),p]);}
function mt(A,alpha){let ans=0n;for(let [e,p]of A)for(let [f,q]of A){let parea=pm(p,q).reduce((s,x,k)=>s+BigInt(x)*LCM[k+1],0n);let u=parea;for(let k=0;k<9;k++){let D=alpha[k]+e[k]+f[k]+1;if(D>32)throw Error("lcm");u*=LCM[D];}ans+=u;}return ans;}
function one(tree,L){let {A,alpha}=rep(tree,L);
let T=A.map(Z=>Z.reduce((s,[,p])=>s+Math.max(...p.map(Math.abs)),0)),mass=alpha.reduce((s,e)=>s*LCM[e+1],l);
let all=T.reduce((s,e)=>s*BigInt(e)**2n,mass);
let opts=[[0],[1],[2],[3],[4],[0,3]].map(I=>{
  let keep=A.map((_,j)=>I.includes(j)), outside=T.reduce((s,u,j)=>keep[j]?s:s*BigInt(u)**2n,1n);
  let W=A.filter((_,j)=>keep[j]).map(Z=>reg(Z)).reduce(pp), Wa=A.filter((_,j)=>keep[j]).map(Z=>reg(Z,true)).reduce(pp);
  let a=mt(W,alpha)*outside,b=mt(Wa,alpha)*outside;
  if(a<0n||a>b)throw Error("signed moment");
  return {I,n:W.length,absn:Wa.length,a,b};});
let sel=opts.reduce((a,b)=>a.a<b.a?a:b), other=opts.reduce((a,b)=>a.b<b.b?a:b);
let frac=(n,d)=>{let h=g(n,d);return[n/h,d/h].join('/');};
return {tree,L,alpha,opts:opts.map(({I,n,absn,a,b})=>({I,n,absn,signed:frac(a*256n,unit*1716n),absolute:frac(b*256n,unit*1716n),gain:Number(b)/Number(a)})),winner:sel.I,ratioToTriangle:frac(all,sel.a),ratioToBestAbs:frac(other.b,sel.a), signedRatioNumeric:Number(other.b)/Number(sel.a)};}

const encode=s=>idx.reduce((a,i)=>a+((s>>i&1)?5**i:0),0);
function mult(A,B){let H=new Map();
for(let [k,v] of A)for(let [j,w]of B){let s=k+j,C=H.get(s)||Array(v.length+w.length-1).fill(0);for(let l=0;l<v.length;l++)for(let m=0;m<w.length;m++)C[l+m]+=v[l]*w[m];H.set(s,C);}
return [...H].filter(([,v])=>v.some(x=>x));}
const polys=supports.map(Z=>Z.map(([s,v])=>[encode(s),Array.isArray(v)?[v[0],v[1]-v[0]]:[v]]));
const Pair=mult(polys[0],polys[3]);let tab=[...polys,Pair].map(A=>{let S=mult(A,A),den=60;
return {before:A.length,after:S.length,pm:S.map(([s,v])=>[s,v.reduce((a,x,k)=>a+x*den/(k+1),0)]).filter(([,v])=>v).length};});

const f=(a,b=1n)=>{if(b<0n){a=-a;b=-b}let h=g(a,b);return[a/h,b/h]};
const fa=([a,b],[c,d])=>f(a*d+c*b,b*d),fs=([a,b],[c,d])=>f(a*d-c*b,b*d),fm=([a,b],[c,d])=>f(a*c,b*d),fp=([a,b],k)=>k>=0?f(a**BigInt(k),b**BigInt(k)):f(b**BigInt(-k),a**BigInt(-k));
const bi=(n,k)=>{let v=1n;for(let j=1;j<=k;j++)v=v*BigInt(n-j+1)/BigInt(j);return v;};
function logI(d){let L=f(0n),z=f(BigInt(d),BigInt(d+2));for(let k=0;k<160;k++){L=fa(L,fm(fp(z,2*k+1),f(2n,BigInt(2*k+1))));}let err=fm(fp(z,321),f(2n*BigInt(d+2)**2n,321n*(BigInt(d+2)**2n-BigInt(d)**2n)));return [L,fa(L,err)];}
let logs=Array.from({length:6},(_,i)=>i?logI(i):null), MI=new Map(),D=10n**42n;
function mr(d,e){let key=d*100+e;if(MI.has(key))return MI.get(key);let n=Math.floor(12/d),A=f(0n),B=0n;
for(let j=0;j<=e;j++){let c=bi(e,j)*((-1)**(e-j)===1?1n:-1n),k=j-n+1;if(k===0){B+=c;continue;}
let m=fs(fp(f(BigInt(d+1)),k),f(1n));A=fa(A,fm(m,f(c,BigInt(k))));}
let [lo,hi]=logs[d],w=f(1n,BigInt(d)**BigInt(e+1)),F=(L)=>fm(fa(A,fm(f(B),L)),w);
let [a,b]=F(B>=0n?lo:hi),[c,v]=F(B>=0n?hi:lo);
if(a<=0n||c<=0n)throw Error("moment");
let R=[a*D/b,(c*D+v-1n)/v];MI.set(key,R);return R;}
function binFor(tree,L){function p(x,g,back){if(x===g)return [];for(let j of tree){let[a,b]=E[j];if(x!==a&&x!==b)continue;let y=x===a?b:a;if(y===back)continue;let q=p(y,g,x);if(q)return [j,...q];}return null;}
let paths=L.map(j=>p(...E[j],-1)),a=tree.map(e=>paths.findIndex(P=>P.includes(e)));return a.map(k=>a.filter(j=>j===k).length);}

function pb(a,b){let c=Array(a.length+b.length-1).fill(0n);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)c[i+j]+=a[i]*b[j];return c;}
const pieces=[
 [f(0n),f(3n,11n),[59n,-41n],[21n,30n]],
 [f(3n,11n),f(8n,11n),[59n,-41n],[18n,41n]],
 [f(8n,11n),f(1n),[51n,-30n],[18n,41n]]];
let mP=Array.from({length:5},()=>f(0n));
for(let [lo,hi,a,b]of pieces){let w=pb(a,b).map(z=>129n*z),v=pb(w,w);
for(let k=0;k<5;k++)for(let j=0;j<v.length;j++){let n=j+k+1;mP[k]=fa(mP[k],fm(f(v[j],BigInt(n)),fs(fp(hi,n),fp(lo,n))));}}
let pDen=mP.reduce((s,[,g0])=>s*g0/g(s,g0),1n), mPint=mP.map(([a,b])=>a*(pDen/b));
let cache=mult(Pair,Pair).map(([e,p])=>{let C=p.reduce((z,x,j)=>z+BigInt(x)*mPint[j],0n);let v=[];for(let j=0;j<10;j++){v.push(e%5);e=Math.floor(e/5)}return[v,C];}).filter(([,C])=>C);
const refl=[0,4,3,2,1,9,8,7,6,5], reflMask=(m)=>idx.reduce((z,e)=>z+((m>>e&1)?(1<<refl[e]):0),0), use=(S,L)=>{let R=reflMask(S);if(S!==R)return S<R;for(let e of L)if(e!==refl[e])return e<refl[e];throw Error('fixed chart');};
const compMask=(M)=>idx.filter(i=>M>>i&1),ct=cache.length;
const remains=[1,2,4],cap=256n;
const Cbin=new Map(), coords=cache.map(([v,c])=>v), weights=cache.map(([v,c])=>c);
function prefix(P,k){if(Cbin.has(P)){let [j,a]=Cbin.get(P);if(j!==k)throw Error('cycle rank ambiguity');return a;}
let E=compMask(P), pop=M=>compMask(M).length;
let mins=remains.map(j=>Math.min(...supports[j].map(([S])=>pop(S&P)))-k);
let off=E.length-6*k+(P>>7&1)-(P&1)+2*mins.reduce((a,b)=>a+b,0);
let z=coords.map(A=>{let D=off;for(let e of E)D+=A[e];if(D<1||D>32)throw Error('ratio '+D);return LCM[D];});Cbin.set(P,[k,z]);return z;}
function preTree(T){let os=T.map(e=>1+Number(e===7)-Number(e===0)+2*remains.reduce((a,j)=>a+Math.min(...supports[j].map(([M])=>M>>e&1)),0));let ts=new Map();
return function(d){let key=d.join('');if(ts.has(key))return ts.get(key);
let matr=T.map((e,j)=>Array.from({length:5},(_,k)=>os[j]+k-1<0 ? null : mr(d[j],os[j]+k-1)[0]));
let matH=T.map((e,j)=>Array.from({length:5},(_,k)=>os[j]+k-1<0 ? null : mr(d[j],os[j]+k-1)[1]));
let a=coords.map((A,k)=>{let q=weights[k],w=q>0n?matH:matr;for(let j=0;j<5;j++)q*=w[j][A[T[j]]];return q;});ts.set(key,a);return a;};}
function calcTree(T){
let tm=mask(T),ch=idx.filter(i=>!(tm>>i&1)),tw=preTree(T), paths=Object.fromEntries(ch.map(j=>[j,mask(p(T,...E[j],-1))]));
let s=0n,n=0,mx=0n;
perm(ch,L=>{if(!use(tm,L))return;let D=T.map(e=>L.findIndex(j=>paths[j]>>e&1));let sz=[0,0,0,0,0];for(let j of D)sz[j]++;let w=tw(D.map(j=>sz[j]));
let R=[],S=0;for(let k=0;k<4;k++){S|=(1<<L[k])|paths[L[k]];R.push(prefix(S,k+1));}
let Q=0n,[a,b,c,d]=R;for(let i=0;i<ct;i++)Q+=w[i]*a[i]*b[i]*c[i]*d[i];if(Q<0n)throw Error('negative upper');s+=Q;if(Q>mx)mx=Q;n++;});
return {s,n,mx};}
function p(tree,x,g,back){if(x===g)return [];for(let j of tree){let [a,b]=E[j];if(x!==a&&x!==b)continue;let y=x===a?b:a;if(y===back)continue;let q=p(tree,y,g,x);if(q)return[j,...q];}return null;}
const denom=1716n*D**5n*l**4n*pDen;
const sc=10n**20n;
function out(n,k){let q=n*cap*BigInt(k);return {ceiling:String((q*sc+denom-1n)/denom),scale:String(sc),decimal:Number(q)/Number(denom)};}

let tm=Date.now(), limit=11500,n=0,N=0n, max=0n,perGaugeIgnored=0, reps=0,timeout=false;
for(let T of trees){if(Date.now()-tm>limit){timeout=true;break;}let z=calcTree(T);N+=z.s;n+=z.n;if(z.n)reps++;if(z.mx>max)max=z.mx;}
let dt=Date.now()-tm;
if(!timeout&&n!==7260)throw Error('chart completeness '+n);
text({timeout,elapsedMS:dt,charts:n,reps,scalarMoments:MI.size,prefixes:Cbin.size,pDen:pDen.toString(),termsPerChart:ct,totalTerms:n*ct,total:out(N,2),largestSingle:out(max,1),exactDenom:String(denom),exactUpperNumerator:String(2n*N*cap)});

```

