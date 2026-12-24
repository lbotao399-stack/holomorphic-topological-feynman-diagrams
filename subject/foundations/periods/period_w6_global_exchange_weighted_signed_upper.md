# Complete certified exchange-weighted upper bound on the positive W6 period

Scope: the **entire** frozen positive W6 deletion projector coefficient M, normalization 1/1716. This evaluates a signed, rigorously dominating envelope, not M itself. The new exact upper certificate is

**M ≤ 5408307344876384471007012334 / 10^20 < 5.408308·10^7.**

It improves the old rigorous 2.3310937497·10^10 global upper by about 431-fold. It remains very far from the known positive lower bound and does not determine the scale or any special value.

## Verified small block and runtime cap

The three tested spanning trees were 01234, 12345, and 01247 in the H edge order (01,02,03,05,06,12,23,35,56,61). Their exact reflection-completed aggregate upper enclosures, rounded upward to denominator 10^20, were respectively 16604772500109254435/10^20, 3894297227759572836749/10^20, and 22045942206538001242/10^20. They used 60+120+120 representative charts in 157 ms. The three previous individual chart answers were separately matched digit-for-digit against direct weighted moment integration. This motivated a bounded full run, with a hard 16.5-second per-tree checked deadline (each tree block is capped by 120 chart iterations). It completed in **2976 ms** without timeout.

Global exact counts: 7260 reflected chart representatives, 63 nonempty representative tree blocks, 1391 cached signed physical monomials per chart, 10,098,660 signed terms accumulated, 35 distinct scalar rational+log moments, and 116 distinct ratio prefix groups. Reflection is free on ordered charts because it fixes only two H edges while fixing a chart would require fixing five labeled ordered chord edges. The factor of two is applied once to the final positive upper sum.

## Cache formula and arithmetic

Let `C` index a monomial in the signed physical pair-square after exact p integration. Its coefficient is a signed integer scaled by 60. Normalize the factors by the chosen cotree monomial, strip each componentwise toric minimum, and use the exchange-product lower bound of period_w6_exchange_product_denominator_signed_chart_bounds.md. Only its separable factors (1+d_f x_f)^(-floor(12/d_f)) enter the weighted moments. The remaining three forest factors are bounded by their coefficient ℓ¹ envelopes, the short current by 16. Neither these simplifications nor the normalized denominator lower bound introduces below-envelope contributions.

For each tree, the tree-fraction offset for original edge e is
1 + 1_(e=r) − 1_(e=mark) + 2Σ_(unretained i) min_(S∈supp P_i) 1_(e∈S).
The weighted scalar moment exponent is this offset plus C_e minus one. This is independent of chord order; the only quadratic-weight variation is the bin cardinality d_f. Therefore all 1391 signed five-moment products can be cached together by the five bin sizes for that fixed tree. If C has positive coefficient the product uses upward endpoints; for negative coefficient it uses downward endpoints, giving a termwise upper envelope despite cancellation.

For each ratio prefix E_k of cycle rank k, normalized cotree support shifts are similarly determined only by its edge bitmask and k. The exponent denominator for C becomes
|E_k|−6k+1_(r∈E_k)−1_(mark∈E_k)+2Σ_(unretained i)[min_(S∈supp P_i)|S∩E_k|−k]+Σ_(e∈E_k) C_e.
It is a positive integer; cache all 1391 resulting rational moment weights once per encountered prefix. Both offset identities are obtained directly by cancelling the two retained factors' stripped exponents against the full chart monomial. The pair cache was not recomputed in any chart.

Tree scalar moment bounds use exact rational arithmetic and the positive atanh log tail as in the three-chart proof; the interval endpoints are outward on denominator 10^42. Ratio weights use exact common LCM(1,…,32). All global accumulation is signed BigInt, followed by outward rounding to denominator 10^20. Binary64 arithmetic is used only for timing and diagnostic decimal display, not for the final upper. No scalar-period evaluation, asymptotic claim, or special-value claim.

Full standalone checker (set text=console.log, and use a JavaScript host with BigInt):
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
let cache=mult(Pair,Pair).map(([e,p])=>{let C=p.reduce((z,x,j)=>z+BigInt(x)*60n/BigInt(j+1),0n);let v=[];for(let j=0;j<10;j++){v.push(e%5);e=Math.floor(e/5)}return[v,C];}).filter(([,C])=>C);

const refl=[0,4,3,2,1,9,8,7,6,5], reflMask=(m)=>idx.reduce((z,e)=>z+((m>>e&1)?(1<<refl[e]):0),0), use=(S,L)=>{let R=reflMask(S);if(S!==R)return S<R;for(let e of L)if(e!==refl[e])return e<refl[e];throw Error('fixed chart');};
const compMask=(M)=>idx.filter(i=>M>>i&1),ct=cache.length;
const remains=[1,2,4], cap=remains.reduce((a,j)=>a*BigInt(supports[j].reduce((s,[,p])=>s+(typeof p==='number'?Math.abs(p):Math.max(...p.map(Math.abs))),0))**2n,256n);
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
const denom=1716n*D**5n*l**4n*60n;
const sc=10n**20n;
function out(n,k){let q=n*cap*BigInt(k);return {ceiling:String((q*sc+denom-1n)/denom),scale:String(sc),decimal:Number(q)/Number(denom)};}

let tm=Date.now(), limit=16500,n=0,N=0n, max=0n,perGaugeIgnored=0, reps=0,timeout=false;
for(let T of trees){if(Date.now()-tm>limit){timeout=true;break;}let z=calcTree(T);N+=z.s;n+=z.n;if(z.n)reps++;if(z.mx>max)max=z.mx;}
let dt=Date.now()-tm;
if(!timeout&&n!==7260)throw Error('chart completeness '+n);
console.log({timeout,elapsedMS:dt,charts:n,reps,scalarMoments:MI.size,prefixes:Cbin.size,termsPerChart:ct,totalTerms:n*ct,total:out(N,2),largestSingle:out(max,1),exactDenom:String(denom),exactUpperNumerator:String(2n*N*cap)});

```
