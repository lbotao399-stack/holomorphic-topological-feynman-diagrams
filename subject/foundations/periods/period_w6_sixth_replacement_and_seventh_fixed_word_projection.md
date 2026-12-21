# Full fixed sixth/seventh W6 endpoint by moving-letter transport (corrected direct certificate)

This replaces the earlier shortcut that extracted a boundary log slot via one manually assembled first-cut subtraction. The direct words reproduce all three earlier q-boundary K contributions on checked rows, but the old full sixth row (3∧13)|5|13 does NOT agree: direct transport gives [0,−8,−3], not [0,0,−5]. Do not use that old row or its modular +5R number. The actual rational residues are from independent forest computation and not affected. The replacement below establishes full sixth nonvanishing and extends to the full fixed seventh endpoint on the pinned outside slice.

## Exact q-fibre functions, including moving lower-length constants

Let q=κ/ξ, a=−κ(1+η)/η,b=−κ,f=−κ/η, and G(a) mean I(0;a;q). All words below are chronological, so integrating an outer letter appends it. For K1, the argument begins at zero, with dlog argument = dlog q−dlog(q−a) and log complement G(b)−G(a). Pair with measure dlog q−dlog(q+κ) over 0→1. No lower-length variable constant term is missing.

For KΔ apply Li₂(−x)=−Li₂(−1/x)−(1/2)log²x−ζ₂, with x=ξ²/D and log x=C−log q−G(a), C=log κ−log(1+η). The inverse argument starts at zero; its logarithmic differential is dlog q+dlog(q−a) and log complement is G(b)+G(f). Pair with the single outer letter b. Include the entire (C−log q−G(a))² expansion by shuffle; the ζ₂ term is a constant-period product even after both further integrations and disappears in the projected indecomposable.

For K2, differentiate the full folded Φ2 with its log product from the previous sixth notes. The logs of the four complements appearing in the moving dilogs have word parts respectively G(0)+G(a)−G(b)−G(f), G(a)−G(b), G(0)−G(f), G(b)−G(a). The three nonzero constant parts are log[(1+η)/κ], log[η/κ], log[η/(1+η)] at the first, third, fourth entries. After differentiating the log product as well, these constants reduce to just −log(η/κ) dlog(q−b); this is included. Since Φ2 at q=0 vanishes exactly, this specifies the entire q primitive. Pair with the outer letter 0. Writing the Φ₂ completion as a variable function before η and κ integration is important; positive-weight “constants” of q that depend on η or κ cannot be dropped prematurely.

## Two independent levels of moving-letter integration

Use standard total differential
d I(A;a1,…,an;B)=Σ_i I(A;omit ai;B) dlog[(a_(i+1)−ai)/(a_(i−1)−ai)]
with a0=A,a_(n+1)=B. Identically equal neighbor differences have zero derivative in the fixed-tangent regularization. All nonzero ratios in the q-to-η recurrence factor immediately: a=b+f, and the only η-dependent pair differences up to constants correspond to 0,−1,1,−κ,ℓ=−κ/(1+κ). Anchor η at 3, with each coefficient a shorter q word evaluated there. Recurse to depth at most three including the explicitly moving logs C and log(η/κ). Append η letter ℓ and integrate from 3 to ∞ with negative sign, the actual sixth orientation. This expresses each H_i(κ) as finite products of q-at-η3 words and η words at (3,∞).

For a sixth fixed evaluation at κ=9, products of positive-weight factors vanish under the coproduct projection. Keep q constants of weight zero only. Apply r=9/η to the η integral; after reversal its endpoints are 0,3 and rational finite letters 0,−9,9,−1,−10. The reversal and dlog pullback are both applied in the checker. This is a direct fixed endpoint computation, not a variable-endpoint symbol specialization.

For the seventh endpoint, retain products of two κ-dependent factors: take the full κ word symbol of each factor by the same exact variation, shuffle, and append the physical letter −1. Integration constants in κ carry positive constant weight and yield products after this last integration, so contribute zero to the projected indecomposable. For the η words, compare −κ and ℓ against fixed 0,−1,1,3, and against each other; for the q-at-η3 words compare linear letters −κ,−κ/3,−4κ/3 and endpoints 0,1. Under q'=3/κ, reverse the path to 0,1; only finite letters {0,−1,−3,−4} survive in the assembled exact word sums (32,48,56 nonzero words). The use of canonical tangent 1 after Möbius changes can differ by constant log times shorter words and hence cannot change the indecomposable projection here.

## Replayed rational endpoint coproduct and actual coefficients

For every fixed word apply the antisymmetrized boundary coproduct δ_(n−1,1), dropping omitted split products, and recurse on the long component until weight two, whose symbol is paired antisymmetrically. In chronological form the forward cut removes each letter and uses its neighbors for the log; the flipped cut retaining only the first or last letter subtracts the open long subinterval. At the bottom use I(A;p,q;B)=Li₂((A−q)/(p−q))−Li₂((B−q)/(p−q)) modulo products and the usual coincident tangent convention. The exact diagnostic rows are vectors on unit H1,H2,HΔ (sixth) and E1,E2,EΔ (seventh).
```
sixth, (2∧5)|3|13 : [0,0,−2]
sixth, (2∧5)|13|3 : [0,0,−4]
seventh, (2∧3)|2|3|2 : [256,−64,136]
seventh, (2∧5)|2|3|2 : [256,−64,72]
```
The first corrected sixth row isolates +2R=9189 mod65521 on the physical signed slice (previous forest R=37355). For seventh, subtract the second listed seventh row from the first to get [0,0,64]. The actual paired coefficient is −R7, with R7=26867 mod65521 from 748 independently checked forest cuts. Thus this fixed endpoint row difference gives **−64R7=49579 mod65521**, nonzero. This is a formal rational-letter coproduct result on the complete pinned seven-variable slice (not the remaining four integrations or numerical transcendence).

## Replay generator and boundary checker

Use these two source strings in standalone JavaScript (set text=console.log). Construct new Function('text',generator)(text) for the seventh word array; construct new Function('text','ker',boundary)(text,array) for the checked rows. For the sixth specialize by replacing the code after 'const ker=' with the sixth tail below, and in the boundary checker replace the final endpoint in the call to cob(zero,w.split(',').map(nF),one) by f(3). This code does not rely on the earlier monodromy shortcut.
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
const etaFixed={'0':0,m1:-1,p1:1,'3':3};
function diffKeta(a,b){
 if(a===b||a==='inf'||b==='inf')return [];
 if(a!=='A'&&a!=='B')[a,b]=[b,a];
 if(a==='A'&&b==='B'||a==='B'&&b==='A')return [['0',2],['m1',-1]];
 if(a==='A'){let c=etaFixed[b];return [[({'0':'0','1':'m1','-1':'p1','3':'m3'})[c],1]];}
 if(a==='B'){let c=etaFixed[b],x=({'0':'0','1':'m1h','3':'m3q'})[c];return x?[[x,1],['m1',-1]]:[['m1',-1]];}
 return [];
}
function diffKq(a,b){
 if(a===b)return [];
 if(a!=='1'&&b!=='1')return [['0',1]];
 let z=a==='1'?b:a;
 return z==='0'?[]:[[({a:'m3q',b:'m1',f:'m3'})[z],1]];
}
const sQ=M(),sE=M(),sC=M();
function qsymbol(w){let k=key(w);if(!w.length)return one;if(sQ.has(k))return sQ.get(k);let R=M(); for(const[u,d]of qdiff(w,diffKq))ax(R,letters(qsymbol(u),d));sQ.set(k,R);return R;}
function esymbol(w){let k=key(w);if(!w.length)return one;if(sE.has(k))return sE.get(k);let R=M();for(let i=0;i<w.length;i++){let a=w[i],b=w[i+1]??'inf',c=w[i-1]??'3',dr=ratio(b,a,c,a,diffKeta);if(dr.length)ax(R,letters(esymbol(w.filter((_,j)=>i!==j)),dr));}sE.set(k,R);return R;}
// K_i(eta): return eta iterated expansion anchored eta=3, each coefficient one q word times log^power.
// State C = log[kappa/(1+eta)] or L = log[eta/kappa].
function estate(w,r,typ){
 const k=typ+':'+r+':'+key(w);if(sC.has(k))return sC.get(k);
 let R=new Map([[r+'|'+key(w)+'|',1]]);
 function extend(A,d,m){for(const[z,c]of A){let [p,u,v]=z.split('|');for(const[a,b]of d)add(R,p+'|'+u+'|'+key([...word(v),a]),m*c*b);}}
 for(const[u,d]of qdiff(w,diffE))extend(estate(u,r,typ),d,1);
 if(r)extend(estate(w,r-1,typ),typ==='C'?[['m1',-1]]:[['0',1]],r);
 sC.set(k,R);return R;
}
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
function Hsymbol(i){
 let raw=M(),full=M(),typ=i===3?'C':'L';
 for(const[w,r,c]of qTerms(i)) ax(raw,estate(w,r,typ),-c);
 for(const[z,c]of raw){let [p,u,v]=z.split('|');p=+p;
  let SQ=qsymbol(word(u)),SP=esymbol([...word(v),'B']);
  if(p){let X=one;while(p--)X=sh(X,singleton(['0'],typ==='C'?1:-1));SQ=sh(SQ,X);}
  ax(full,sh(SQ,SP),c);
 }
 return full;
}
// Seventh initial/final variable change: q'=3/kappa, reversal (1->0).
const qrat={'m1':-3,'p1':3,'m3':-1,'m1h':-6,'m3q':-4};
function qAtFixedSeventh(S){
 let R=M();
 for(let[k,c]of S){let r=one;for(const x of [...word(k),'m1'].reverse()){
   let A=x==='0'?[['0',-1]]:[[String(qrat[x]),1],['0',-1]];
   if(A.some(([y])=>y==='undefined'))throw Error(x);r=letters(r,A);
 }ax(R,r,-c);}
 return R;
}
const ker=[1,2,3].map(i=>qAtFixedSeventh(Hsymbol(i)));
text({qTerms:[1,2,3].map(i=>qTerms(i).length),k:ker.map(a=>[a.size,[...a.values()].some(x=>!Number.isInteger(x))]),letters:[...new Set(ker.flatMap(a=>[...a.keys()].flatMap(word)))]});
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
let C=ker.map(K=>{let R=new Map();for(let[w,c]of K)for(const[k,a]of cob(zero,w.split(',').map(nF),one))R.set(k,(R.get(k)??0)+a*c);return R;});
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
Sixth tail:
```javascript

const etaVal={'m1':-9,'p1':9,'A':-1,'B':-10};
function anchorSixth(i){
 let R=M(),typ=i===3?'C':'L';
 for(const[w,r,c]of qTerms(i))for (const[z,a]of estate(w,r,typ)){
  let [p,u,v]=z.split('|');if(+p||u)continue;
  let h=one;for(const x of [...word(v),'B'].reverse())h=letters(h,x==='0'?[['0',-1]]:[[String(etaVal[x]),1],['0',-1]]);
  ax(R,h,-c); 
 }return [...R];
}
return [1,2,3].map(anchorSixth);

```


See [the complementary exact forest-residue replay](period_w6_actual_seventh_residue.md). A separate cold replay verified both sixth probes and both seventh rows.
