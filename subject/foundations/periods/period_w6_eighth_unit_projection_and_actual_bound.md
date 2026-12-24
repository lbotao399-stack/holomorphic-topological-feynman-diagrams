# W6 eighth fixed endpoint: unit separator, exact actual residue bound, and replay

Scope: eighth physical resistance s=t05 in the direct order, remaining outside t56,t61=1 and t06=2, t01=1. This is not the full eleven-variable W6 period. At staging this note the unit fixed projection is exact, but the actual eighth rational residue is not yet computed.

## Exact next geometry and ordered integral

The independent spanning-tree table gives h=2sv, g0=v[6s+(8+4s)w], b0=g0+h, j=5s+(5+3s)w+(5+s)v and d=8s+4(s+2)(w+v). Let κ=g0/h=3+(2+4/s)w, β=(5+s)/(2s), ξ=g/h, η=j/h. Then ξ ranges κ→∞, η ranges ∞→β, and d=2s[(κ+1)η+κ]/(η−β). The fixed seventh kernel is
E_i(β)=∫_(κ=3)^∞ dlog(κ+1)∫_(η=∞)^β K_i(η,κ)dlog(η+κ/(κ+1)),
where K_i are the exact three q-fibre channels from the fixed seventh note, with paired G3 last.

After changing order on the ordinary convergent unit integrals, the kernel product satisfies dκ/(κ+1) dη/(η+κ/(κ+1)) = dη/(η+1) dκ/(κ+η/(η+1)). Thus
  dE_i(β)=J_i(β)dlog(β+1),
  J_i(η)=∫_(κ=3)^∞ K_i(η,κ)dlog(κ+η/(η+1)).
One can justify interchange separately for all three signs using absolute majorants: K1 and KΔ use the bounds in prior notes, and K2 after cancellation of its individual endpoint constants has Φ2 bounded by sums of log(1+ξ/η)/(ξ+1), O(1/[η(ξ+1)]), and 2 log(1+η/ξ)/(η+1) on η≥1/2, ξ≥3 (a fixed constant in place of 2 suffices on this enlarged region). These are integrable separately against the physical three measures (split ξ=η, integrate the two log tails). The paired channel G3 EΔ is real and positive on β>0.

For fixed s the localization and exact scaling in the seventh proof persist: t,u residues use only 1/(s v) and 1/d, the v residue introduces d0=d|_(v=0)=8s+4(s+2)w, and the w residue introduces its derivative 4(s+2). Thus actual R7_i(s) lies in Q[s,1/s,1/(s+2)]. At s∞ the normalized denominators retain unit v- and w-linear leading coefficients after rescaling T,G,W,V by s, with d,h∼s, U∼s and F≤s⁵ (wedge 56/05 excludes the large edge05). Measure has degree zero, r=v fixed, hence O(s^-4). Their simple s residues pair oppositely. In β, ds/s−d(s+2)/(s+2)=−dlog(β+3/4), and s endpoints 0→∞ map β∞→1/2. Since the seventh top piece is −Σ R7_i(s) E_i(β), the eighth top piece is +Σ R8_i U_i, where R8_i=Res_(s=0)R7_i(s)ds and U_i=∫_(β=∞)^(1/2) E_i(β)dlog(β+3/4). Rational exact pieces lower weight under IBP.

## Exact β transport and fixed sixth-level unit coproduct

Anchor κ at 3 and transport the exact q-word state by κ before transporting η. The q letters are 0,−κ,−κ/η,−κ(1+η)/η, and endpoints 0,1. Their κ moving differences factor over κ letters 0,−1,−η,−η/(1+η); after appending the κ outer letter −η/(1+η), transport the resulting κ words to η before adding both chronological outer letters −1,−3/4. The η sufficient top alphabet is {0,−1,1,−3,−3/4,1/2,∞}. In particular all variable log products in K2 and KΔ are kept before shuffling the η words. The eta base constants independent of η do fall out of the indecomposable fixed eighth projection. Under r=3/η the final endpoint is 6 and actual words only involve {0,−1,−3,−4}. The three exact unit word sets have 64,92,100 terms. The iterated δ row (3∧5)|2|2|2|3 is **[0,0,−38]**, with independent rows (2∧5)|3|5|2|3=[0,0,−4] and (2∧5)|2|3|5|2=[0,0,4]. Hence one actual G3 rational residue is enough to settle full fixed eighth formal nonvanishing; no actual claim is made here.

Independent check of previous seventh result: omit outer η letter −3/4 and set η upper endpoint 3 (compact endpoint 1). This κ-first generator is algebraically a different word list modulo products, but matches **all 46 nonzero iterated coproduct rows exactly** from the original η-first fixed seventh calculation, including its two separating rows. It does not use the previous generator's η-first transport.

## G3 eighth modular calculation bound

At s→0 scale physical v,w as s, local t,u as s, T,G by s², Wlocal,Vlocal by s³, x by s. Then U=s⁴ times a normalized polynomial (using TU identity), y has order one but its Vlocal differential has scale s; the seven-variable differential dx dy dz dt du dv dw times r=v scales as s⁸. The seven small edges x,z,t,u,v,w,s include three independent cycles on {0,2,3,4,5}. Each nonzero forest monomial comes from a full tree and must omit at least three of those edges. Therefore F=O(s¹⁸), and R7(s)=O(s^(8+36−56))=O(s^-12). The units are d/s and h/s²=2(v/s), with ∂(d0/s)/∂(w/s)=4(s+2)→8. In the G3 local W0=Gt evaluation, t/s and G/s² remain the specified nonzero formal local rational functions; the residues do not see additional vanishing scalar units.

At λ=s+2→0, scale v,w,x,T,G by λ^-1 and Wlocal,Vlocal by λ^-2; now physical t,u,y,z also scale λ^-1; U=λ^-3 times a normalized polynomial and differential times r scales λ^-8. The seven large edges x,y,z,t,u,v,w must retain at least three in each full tree to connect vertices 2,3,4 to the connected small-edge component; the (12,02) wedge retains at least four because both mandatory edges connect only vertex2, leaving 3 and 4 to be attached by ≥2 other edges. Thus F has large-degree ≤23 and R7(s)=O(λ^(42−8−46))=O(λ^-12). The new d is 8s+4(wλ+vλ), with d0 derivative 4 in wλ, and hλ=2s(vλ), so coefficient extraction carries no extra outside scalar poles. Therefore P(s)=s^12(s+2)^12 R7(s) is polynomial of degree≤20.

For each fixed regular s, the first two finite interpolation bounds also persist. Put δ=d0, a=4(s+2), v=δσ. Then d=δ(1+aσ), h=2sδσ, g0=(δ−2s)δσ and j is affine in δ. Scaling T,G,Wlocal,Vlocal by δ gives t,z,x independent of δ, u affine, y affine in δ^-1, U=δ times a δ-independent polynomial and Jacobian times r=δ². The same star4 support gives F Laurent exponents [-5,11] and R(δ,s)=Res_(v=0)ρ has exponents [-22,10]. The δ^-1 coefficient divided by a is R7(s). At fixed δ,s, f(σ)=δ ρ(δσ) has numerator degree≤20 over σ^12(1+aσ)^11 by the same v local estimates as the sixth proof (all outside s units regarded formal). These degree bounds justify three successive finite-field coefficient filters.

## Unit replay

Eighth Kirchhoff table (outputs the s,w membership blocks in order 0,64,128,192):
```javascript

const E=[[0,1],[0,2],[0,3],[0,4],[0,5],[0,6],[1,2],[2,3],[3,4],[4,5],[5,6],[6,1]],v=[1,2,3,4,5,6],N=E.map(([a,b])=>v.map(x=>Number(a===x)-Number(b===x))),edges=E.map((_,i)=>i);
function trees(){let C=[];for(let m=0;m<4096;m++){let d=Array.from({length:7},(_,j)=>j),cnt=0,root=j=>d[j]===j?j:root(d[j]);for(let j=0;j<12;j++)if(m>>j&1){let [a,b]=E[j],p=root(a),q=root(b);if(p!==q)d[q]=p,cnt++;else {cnt=-10;break;}}if(cnt===6)C.push(m);}return C;}
const vars=[1,6,7,2,8,3,9,4];let U=Array(256).fill(0);
for(let m of trees()){let k=vars.reduce((s,e,i)=>s+(!(m>>e&1)?2**i:0),0);U[k]+=m>>5&1?1:2;}
for (const z of [0,64,128,192]) {const h=i=>Array.from({length:2},(_,j)=>Array.from({length:2},(_,k)=>U[z+i+16*j+32*k]));let a=h(8),b=h(10),c=h(12),d=h(14),f=h(9),g=f.map((r,i)=>r.map((x,j)=>(x+b[i][j]-c[i][j])/2));
text({a,b,c,d,f,g,h:b.map((a,i)=>a.map((x,j)=>x-g[i][j])),j:f.map((a,i)=>a.map((x,j)=>x-g[i][j]))});
}
```
Unit generator and boundary checker, same standalone invocation conventions as prior seventh proof:
```javascript

const sep=',', key=w=>w.join(sep), word=k=>k?k.split(sep):[], M=()=>new Map(), add=(m,k,c)=>{let z=(m.get(k)||0)+c;if(z)m.set(k,z);else m.delete(k);};
function ax(M,A,a=1){for(const[k,c]of A)add(M,k,a*c);return M;}
function app(A,z){let R=M();for(const[k,c]of A)add(R,key([...word(k),z]),c);return R;}
function letters(A,zs){let R=M();for(const[z,c]of zs)ax(R,app(A,z),c);return R;}
const one=new Map([['',1]]);
function sh(A,B){let R=M();function walk(a,b,u,c){if(!a.length||!b.length){add(R,key([...u,...a,...b]),c);return;}walk(a.slice(1),b,[...u,a[0]],c);walk(a,b.slice(1),[...u,b[0]],c);}
 for(const[k,c]of A)for(const[j,d]of B)walk(word(k),word(j),[],c*d);return R;}
const singleton=(w,c=1)=>new Map([[key(w),c]]);
const ePairs=new Map([
 ['0:f',[['0',-1]]],['0:a',[['m1',1],['0',-1]]],['b:f',[['p1',1],['0',-1]]],['b:a',[['0',-1]]],['1:f',[['A',1],['0',-1]]],['1:a',[['B',1],['0',-1]]],
]);
function diffE(a,b){return ePairs.get(a+':'+b)??ePairs.get(b+':'+a)??[];}
function ratio(a,b,c,d,F){let R=M();for(const[z,v]of F(a,b))add(R,z,v);for(const[z,v]of F(c,d))add(R,z,-v);return [...R];}
function qdiff(w,F){let R=[];for(let i=0;i<w.length;i++){let a=w[i],b=w[i+1]??'1',c=w[i-1]??'0';let dr=ratio(b,a,c,a,F);if(dr.length)R.push([w.filter((_,j)=>i!==j),dr]);}return R;}

const kfixed={'0':0,'m1':-1,'3':3},q3= new Map([['A',[['m3',1],['0',-1]]],['B',[['m3q',1],['0',-1]]]]);
function diffKq(a,b){
 if(a===b)return [];if(a!=='1'&&b!=='1')return [['0',1]];
 const z=a==='1'?b:a;
 return z==='0'?[]:[[({a:'B',b:'m1',f:'A'})[z],1]];
}
function diffEtaK(a,b){
 if(a===b||a==='inf'||b==='inf')return [];
 if(a!=='A'&&a!=='B')[a,b]=[b,a];
 if(a==='A'&&b==='B'||a==='B'&&b==='A')return [['0',2],['m1',-1]];
 if(a==='A'){let c=kfixed[b];return [[({'0':'0','-1':'p1','3':'m3'})[c],1]];}
 if(a==='B'){let c=kfixed[b],x=({'0':'0','3':'m3q'})[c];return x?[[x,1],['m1',-1]]:[['m1',-1]];}
 return [];
}
function dQ3(a,b){return diffE(a,b).flatMap(([z,v])=>z==='A'?[['m3',v]]:z==='B'?[['m3q',v]]:[[z,v]]);}
const qCache=M(), kCache=M(), Kstate=M();
function qEtaSymbol(w){let k=key(w);if(!w.length)return one;if(qCache.has(k))return qCache.get(k);let R=M();for(const[u,d]of qdiff(w,dQ3))ax(R,letters(qEtaSymbol(u),d));qCache.set(k,R);return R;}
function kEtaSymbol(w){let k=key(w);if(!w.length)return one;if(kCache.has(k))return kCache.get(k);let R=M();for(let i=0;i<w.length;i++){let a=w[i],b=w[i+1]??'inf',c=w[i-1]??'3',dr=ratio(b,a,c,a,diffEtaK);if(dr.length)ax(R,letters(kEtaSymbol(w.filter((_,j)=>i!==j)),dr));}kCache.set(k,R);return R;}
function kEstate(w,r,typ){let k=typ+':'+r+':'+key(w);if(Kstate.has(k))return Kstate.get(k);
 let R=new Map([[r+'|'+key(w)+'|',1]]);
 function extend(A,d,m){for(const[z,c]of A){let [p,u,v]=z.split('|');for(const[a,b]of d)add(R,p+'|'+u+'|'+key([...word(v),a]),m*c*b);}}
 for(const[u,d]of qdiff(w,diffKq))extend(kEstate(u,r,typ),d,1);
 if(r)extend(kEstate(w,r-1,typ),[['0',typ==='C'?1:-1]],r);
 Kstate.set(k,R);return R;}
function qTerms(i){
 let R=[];
 if(i===1){
   for(const[y,u]of [['b',1],['a',-1]])for(const[x,v]of [['0',1],['a',-1]])for(const[z,s]of [['0',1],['b',-1]])R.push([[y,x,z],0,-u*v*s]);
 } else if(i===3){
   for(const[y,u]of [['b',1],['f',1]])for(const[x,v]of [['0',1],['a',1]])R.push([[y,x,'b'],0,u*v]);
   for(const a of ['0','a']){
     R.push([[a,'b'],1,1]);
     for(const b of ['0','a'])R.push([[a,b,'b'],0,-1]);
   }
   R.push([['b'],2,-0.5]);
 } else {
   // dPhi2=sum log-complement * dlog R - differential log product
   let add2=(ys,xs,s)=>{for(const[y,u]of ys)for(const[x,v]of xs)R.push([[y,x,'0'],0,s*u*v]);};
   add2([['0',1],['a',1],['b',-1],['f',-1]],[['b',-1],['f',-1]],1);
   add2([['a',1],['b',-1]],[['0',1],['b',-1]],1);
   add2([['0',1],['f',-1]],[['f',-1]],-1);
   add2([['b',1],['a',-1]],[['a',-1]],1);
   add2([['b',1],['a',-1]],[['f',1],['a',-1]],-1);
   add2([['f',1],['a',-1]],[['b',1],['a',-1]],-1);
   R.push([['b','0'],1,-1]);
 } return R;
}

function Jsymbol(i){let raw=M(),full=M(),typ=i===3?'C':'L';
  for(const[w,r,c]of qTerms(i))ax(raw,kEstate(w,r,typ),c);
  for(const[z,c]of raw){let [p,u,v]=z.split('|');p=+p;
   let SQ=qEtaSymbol(word(u)),SP=kEtaSymbol([...word(v),'B']);
   if(p){let X=one;while(p--)X=sh(X,singleton([typ==='C'?'m1':'0'],typ==='C'?-1:1));SQ=sh(SQ,X);}
   ax(full,sh(SQ,SP),c);
  }return full;}
const qrat={m1:-3,p1:3,m3:-1,m3q:-4};
function qAtFixedEighth(S){
 let R=M();
 for(let[k,c]of S){let r=one;for(const x of [...word(k),'m1','m3q']){
   let A=x==='0'?[['0',-1]]:[[String(qrat[x]),1],['0',-1]];
   if(A.some(([y])=>y==='undefined'))throw Error(x);r=letters(r,A);
 }ax(R,r,c);}
 return R;
}
const J=[1,2,3].map(Jsymbol),ker=J.map(qAtFixedEighth);
text({Jsizes:J.map(a=>a.size),k:ker.map(a=>[a.size,[...a.values()].some(x=>!Number.isInteger(x))]),letters:[...new Set(ker.flatMap(a=>[...a.keys()].flatMap(word)))]});
return ker.map(a=>[...a]);

```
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


const nF=x=>f(+x), cache=new Map();
function cob(A,W,B){
 let k=[A,...W,B].map(x=>x.join('/')).join('|');if(cache.has(k))return cache.get(k);
 let R=new Map(),n=W.length,Q=[A,...W,B];
 if(n===2){R=two(A,...W,B);cache.set(k,R);return R;}
 if(eq(A,B)){cache.set(k,R);return R;}
 function add(U,L,s){for(let [k,a]of U)for(let [p,b]of L)R.set(k+'|'+p,(R.get(k+'|'+p)??0)+s*a*b);}
 for(let i=1;i<=n;i++)add(cob(A,W.filter((_,j)=>j!==i-1),B),oneI(Q[i-1],Q[i],Q[i+1]),1);
 add(cob(Q[1],W.slice(1),B),oneI(A,Q[1],B),-1);
 add(cob(A,W.slice(0,-1),Q[n]),oneI(A,Q[n],B),-1);
 cache.set(k,R);return R;
}
let C=ker.map(K=>{let R=new Map();for(let[w,c]of K)for(const[k,a]of cob(zero,w.split(',').map(nF),f(6)))R.set(k,(R.get(k)??0)+a*c);return R;});
let rows=[...new Set(C.flatMap(a=>[...a.keys()]))].map(k=>[k,C.map(a=>a.get(k)??0)]).filter(z=>z[1].some(x=>x));
const gg=(a,b)=>b?gg(b,a%b):Math.abs(a);
let best=[Infinity],direct=rows.filter(([,z])=>!z[0]&&!z[1]&&z[2]);for(let r of direct) if(best[0]>1)best=[1,[[r[0],1,r[1]]],r[1][2]];
for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){let[u,v]=[rows[i][1],rows[j][1]],k=u.slice(0,2).findIndex((x,k)=>x||v[k]);if(k<0)continue;
 let[a,b]=[v[k],-u[k]],g=gg(a,b);a/=g;b/=g;
 if(a*u[1-k]+b*v[1-k]||!(a*u[2]+b*v[2]))continue;
 let score=Math.abs(a)+Math.abs(b);if(score<best[0])best=[score,[[rows[i][0],a,u],[rows[j][0],b,v]],a*u[2]+b*v[2]];
}
text({size:rows.length,direct,best,rows:rows.filter(r=>r[0].endsWith('|5'))});

```
To check seventh, drop 'm3q' in the final append of both outer letters and replace endpoint f(6) by one; all 46 nonzero rows agree with the prior seventh arrays, not just the isolate.


The unit replay reproduces the exact three word counts and three separating rows. The rational G3 eighth residue has not yet been evaluated.
