# Deterministic independent sixth-coordinate cut at t04=2

Scope: this is a second genuine exact cut of the complete *fifth* slice, at physical sixth resistance v=t04=2. It isolates the same signed rational coefficient needed by the sixth moving-puncture strategy, and does not evaluate the sixth endpoint or claim nonzero sixth weight-four. All other fixed edges one except t06=2; physical gauge t01=1. Source and numerator remain pinned; the radial multiplier r=v is now two.

## Exact normalized cut and nondegeneration

At v=2 the generic table gives a=26+29u, b=40+44u, f=61+44u, g=36+44u, h=4,j=25,c=29,d=44. The completed fifth interval in ξ=g/h remains (9,∞), and η=j/h=25/4. Its two moving finite punctures are −25/4 and −25/29, which are distinct from the fixed 0,−1,−1/2,1,9; none crosses the physical integration path. At u=1 the G test is 80 and the two fourth t poles at L=0, J=0 are −21/11,−11/5 and distinct. The sixth cut v=1 gave η=19/2, so this is an independent rational moving-puncture configuration, not a repeated fixture.

## Actual signed residue and independent inner check

Use the same precise nested-streaming identity as in period_w6_fifth_weight3_streamed_residue_certificate.md, with d=44,h=4,j=25,g₀=36 and multiply actual r/11 by two. The forest coefficients also weight every cotree occurrence of physical edge t04 by 2 (in addition to t06 by 2). The bounded modular replay streamed 115517 nonzero square coefficients in 57628419 pair products, took 12789 ms under its 18000-ms checked cap, and gives
```
inner t residue at u=1, G=80: 19059 mod 65521
outer u residue r_(3,g):     36870 mod 65521.
```
An independent 47-node degree-46 fourth endpoint interpolation at this outside cut gives residue pairs (L pole then other) [64035,1486], [47948,17573], [19059,46462], and all three off-grid exact checks pass. It reproduces the inner residue 19059. The streamed arithmetic remains exact: each forest term has total degree at most four in T,G after scaling by T² (at most two of the incident star3 edges z,t,u occur), so the six-factor F degree is ≤24 in each, its square ≤48, and packed 49×49 T/G arrays are sufficient. All residue and binomial units are valid modulo 65521 as before, now d=44,h=4 and comparison values 80,84 are units.

## Boundary-pair projector adapted to the new rational letters

Use the complete fifth endpoint coproduct, not a variable-cutoff symbol. The top four signed kernels remain (G1,b),(G2,g),(G3,b),(G3,g). In the respective compact coordinates q=40/b or 36/g, the fixed integrals again have endpoints 0,1. The moving letter −κ(1+η)/η is now −261/25 in the g-kernel and the other two finite g letters are −9 and −36/25; the b-kernel letters follow the same formula. Generate the exact hyperlog words from the full Φ functions including their log-product terms, as in period_w6_fixed_fifth_endpoint_weight3_cobracket.md, then apply Δ₂,₁−swap Δ₁,₂ with both boundary pairs. The two exact projection vectors on the four coefficient channels are
```
(5∧29)⊗11 :  [0, 4, 4, 2]
(5∧61)⊗29 :  [0,−4,−4,−4].
```
Hence the negative sum isolates [0,0,0,2], and the projected **complete fifth endpoint top symbol at this second cut** is 2·36870=8219 mod 65521, nonzero. This is again an indecomposable formal endpoint statement, not a number-independence test. In particular the rational coefficient r_(3,g)(v) transported into the sixth strategy is not constant: its reductions 8548 at v=1 and 36870 at v=2 differ at two genuine nonsingular configurations. A nonconstant rational prefactor is not itself proof of a nonzero sixth simple residue; it may still be a rational derivative. No extrapolation or sixth weight claim.

Three independent standalone checkers follow (set text=console.log and run separately). First: exact boundary word vectors and isolating pair. Second: streamed nested residue. Third: independent inner t interpolation.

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

const roots={g:f(0),b:f(-4),f:f(-25),a:f(-100,29)};
const Phi={
 1:[['li',1,{a:-1},{b:1,a:-1}]],
 3:[['li',1,{g:2,a:-1},{b:1,f:1,a:-1}]],
 2:[['li',-1,{g:2,b:-1,f:-1},{a:1,b:-1,f:-1}],['li',-1,{b:-1},{a:1,b:-1}],['li',1,{g:1,f:-1},{f:-1}],['li',-1,{g:1,a:-1},{b:1,a:-1}],['prod',-1,{f:1,a:-1},{b:1,a:-1}]]
};
const words=(phi,d)=>{
 let D=d==='g'?zero:f(4),S=d==='g'?f(36):f(40);
 function vfold(r){let q=new Map();for(let[k,v]of Object.entries(r)){let s=add(roots[k],D);let name=eq(s,zero)?null:div(S,s);if(name)q.set(name.join('/'),(q.get(name.join('/'))??0)+v);q.set('0/1',(q.get('0/1')??0)-v);}return [...q].filter(z=>z[1]);}
 let W=new Map();function a(k,v){W.set(k,(W.get(k)??0)+v);}
 for(let [kind,sign,R,B]of Phi[phi]) for(let [x,u]of vfold(R))for(let [y,v]of vfold(B)){
 let c=sign*u*v;
 if(kind==='li')a(x+';'+y,-c);else{a(x+';'+y,c);a(y+';'+x,c);}}
 return [...W].filter(z=>z[1]);
};
const parse=s=>f(...s.split('/').map(BigInt)), groups=[[1,'b'],[2,'g'],[3,'b'],[3,'g']];
let C=groups.map(([i,d])=>{let R=new Map(), W=words(i,d);
for(let [z,s]of W){let[x,y]=z.split(';').map(parse);for(let[k,a]of co(zero,[y,x,zero],one))R.set(k,(R.get(k)??0)+s*a);}
return R;});
let keys=[...new Set(C.flatMap(a=>[...a.keys()]))],rows=keys.map(k=>[k,C.map(R=>R.get(k)??0)]).filter(z=>z[1].some(x=>x));

function detM(A){if(A.length===1)return A[0][0];return A[0].reduce((z,v,j)=>z+(j%2?-1:1)*v*detM(A.slice(1).map(r=>r.filter((_,i)=>i!==j))),0);}
let best=null;
for(let i=0;i<rows.length;i++)for(let j=i+1;j<rows.length;j++){
 let U=rows[i][1],V=rows[j][1],k=U.slice(0,3).findIndex((x,i)=>x||V[i]);if(k<0)continue;
 let a=V[k],b=-U[k];if(U.every((x,i)=>i===3||a*x+b*V[i]===0)&&a*U[3]+b*V[3]){
  let q=Number(g(BigInt(a),BigInt(b)));a/=q;b/=q;let d=a*U[3]+b*V[3],score=Math.abs(a)+Math.abs(b);
 if(!best||score<best[0])best=[score,[[rows[i][0],a,U],[rows[j][0],b,V]],d];}}
text(best);
```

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
 let T=idx.filter(e=>!S.includes(e)&&!ef.includes(e)), code=Number(T.includes(1))+2*Number(T.includes(6))+4*Number(T.includes(7))+8*Number(T.includes(2))+16*Number(T.includes(8));addN(M,code,mod(b0*(T.includes(5)?2:1)*(T.includes(3)?2:1)));}
return [...M].filter(z=>z[1]);}
let FSH=[...pairs.map(a=>rawU(a,[SP,SM])),rawU([3],[SP])],d=44,h=4,jj=25;
const X=2**24,UU=2**18,W=2**12,T=64,G=1, id=inv[d];
let tv=[[T,id],[G,mod(-id)],[0,mod(-h*id)]],uv=[[G,id],[0,mod(-36*id)]],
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
let mom=Array.from({length:11},(_,n)=>mm(2,fac[n],fac[12-n],inv[11],inv[fac[13]]));
const lookup=a=>Array.from({length:241},(_,i)=>pw(a,i-120)), ds=lookup(d), gs=lookup(80), ts=lookup(-84), hs=lookup(h), nhs=lookup(-h);let U16=new Uint16Array(SZ),res=0,at50=0,nnz=0,pairsN=0,now=Date.now(),limit=18000,done=true;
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
text({done,elapsed:Date.now()-now,nnz,pairsN,at50,res});
```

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
let AA=U(Z),BB=sub(U(O),AA);
function R(x){t[1]=x;let G=Array.from({length:6},()=>Array(8).fill(Z));
for(let j=0;j<E.length;j++){let [a,b]=E[j],d=div(O,t[j]);for(let[u,l]of [[a,1],[b,-1]])if(u)for(let[v,k]of [[a,1],[b,-1]])if(v)G[u-1][v-1]=add(G[u-1][v-1],mul(d,F(l*k)));}
for(let i=0;i<6;i++){G[i][6]=F(sp[i+1]);G[i][7]=F(sm[i+1]);}
for(let i=0;i<6;i++){let q=G[i][i];for(let k=i;k<8;k++)G[i][k]=div(G[i][k],q);for(let j=0;j<6;j++)if(j!==i){let a=G[j][i];for(let k=i;k<8;k++)G[j][k]=sub(G[j][k],mul(a,G[i][k]));}}
let P=[[Z,Z],...G.map(a=>a.slice(6))], Y=E.map(([i,j],k)=>[0,1].map(s=>div(sub(P[i][s],P[j][s]),t[k])));
return det([0,1].flatMap(s=>C.map(r=>[...r.slice(1).map((c,j)=>mul(F(c),Y[j+1][s])),s?F(r[3]):Z])));
}
function val(th){let x=div(mul(AA,th),mul(BB,sub(O,th)));return div(R(x),sub(O,th));}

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
function raw(ef,Q){let M=new Map();for(let S of choose(idx.filter(x=>!ef.includes(x)),6-ef.length)){
 let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;
 let b0=a*idet([...V,...Q]);if(!b0)continue;
 let T=idx.filter(e=>!S.includes(e)&&!ef.includes(e)), code=Number(T.includes(1))+2*Number(T.includes(6))+4*Number(T.includes(7))+8*Number(T.includes(2));
 addN(M,code,mod(b0*(T.includes(5)?2:1)*(T.includes(3)?2:1)));}
return [...M].filter(z=>z[1]);}
let FS=[...pairs.map(a=>raw(a,[SP,SM])),raw([3],[SP])],mom=Array.from({length:11},(_,n)=>mm(2,fac[n],fac[12-n],inv[11],inv[fac[13]]));
function coeffE(t,l,J){
 let FT=FS.map(P=>{let Z=new Map();for(let [k,b] of P){let [x,y,z,T]=[1,2,4,8].map(v=>Number(Boolean(k&v))),g=mm(b,pw(t,T),pw(l,2-y-z));
 for(let [i,a]of y?[[0,mod(-J)],[1,prime-1],[64,1]]:[[0,1]])
 for(let [j,b]of z?[[0,mod(-80*t)],[1,1]]:[[0,1]])addN(Z,4096*x+i+j,mm(g,a,b));}return [...Z].filter(e=>e[1]);});
 let F=FT.reduce(times),U=times(F,F),E=new Map();
 for(let [k,v]of U){let n=Math.floor(k/4096),j=(k>>6)&63,w=k&63,key=16*n+j;
 if(!E.has(key))E.set(key,Array(25).fill(0));E.get(key)[w]=v;}
 return [...E].map(([q,e])=>[Math.floor(q/16),q%16,e]);
}
function serPow(a,b,e,d){return Array.from({length:d+1},(_,i)=>mm(bi(e,i),pw(a,e-i),pw(b,i)));}
function mulSer(A,B,n){let C=Array(n+1).fill(0);for(let i=0;i<=n;i++)for(let j=0;j+i<=n;j++)C[i+j]=mod(C[i+j]+mulm(A[i],B[j]));return C;}
function evalG(t){
 let L=mod(84+44*t),J=mod(55+25*t),K=mod(55+29*t),t2=mod(4*t),wA=mod(-4*t),wB=mod(-J),w0=mod(80*t);
 let cacheA=new Map(),cacheB=new Map(),cacheV=new Map();function Eshift(e,w,max){let u=Array(max+1).fill(0);for(let i=0;i<=max;i++)for(let j=i;j<e.length;j++)if(e[j])u[i]=mod(u[i]+mm(e[j],bi(j,i),pw(w,j-i)));return u;}
 let RA=0,RB=0,Va=0,Vb=0,V0=0;
 for(let [n,j,e] of coeffE(t,L,J)){
  let sc=mm(mom[n],pw(L,-12-n));if(j>n){
   let r0=j-n-1,ee=Eshift(e,wA,r0);
   for(let v=0;v<=11-n;v++){let r=12-n-v,ex=2*(j-n-1-v),v0=mod(K*wA+4*t*J);
    let co=mm(sc,bi(j-n-1,v),inv[r]);if(!co)continue;
    let kk=ex+100*r;if(!cacheA.has(kk))cacheA.set(kk,mulSer(serPow(wA,1,ex,10),serPow(v0,K,-r,10),10));
    let q=cacheA.get(kk),term=0;for(let i=0;i<=r0;i++)term=mod(term+mulm(ee[i],q[r0-i]));RA=mod(RA+mulm(co,term));
   }
  }
  if(j<=n){let q0=n-j,ee=q0?Eshift(e,wB,q0-1):[];
   for(let v=0;v<q0;v++){let r=q0-v,ex=-2*(13-n+v),co=mm(sc,mod((13-n)%2?-1:1),bi(12-n+v,v),inv[r]);let key=v+100*(-ex);
    if(!cacheB.has(key))cacheB.set(key,mulSer(serPow(mod(wB+t2),1,v,10),serPow(wB,1,ex,10),10));
    let q=cacheB.get(key), term=0;for(let i=0;i<r;i++)term=mod(term+mulm(ee[i],q[r-1-i]));RB=mod(RB+mulm(co,term));
   }
   let c0=mm(sc,mod((13-n)%2?1:-1),bi(12-j,q0)),power= -2*(13-j),key=q0+100*(-power);
   if(!cacheV.has(key)){
    let VV=Array.from({length:25},(_,m)=>[wA,wB,w0].map(w=>{let z=0;for(let h=0;h<=q0;h++){let ex=power+h+m+1,c1=mm(bi(q0,h),pw(t2,q0-h));if(ex===0)return NaN;z=mod(z+mm(c1,inv[mod(ex)],pw(w,ex)));}return z;}));
    cacheV.set(key,VV);}
   let vv=cacheV.get(key);
   for(let m=0;m<25;m++)if(e[m]){let z=vv[m];
    if(z.some(Number.isNaN))throw Error('termwise V residue');let w=mulm(c0,e[m]);Va=mod(Va+mulm(w,z[0]));Vb=mod(Vb+mulm(w,z[1]));V0=mod(V0+mulm(w,z[2]));}
  }
 }
 return [mm(mod(Va-RA),inv[L]),mm(mod(Vb-RB),inv[L]),mm(mod(-V0),inv[L])];
}
const strmod=s=>{let [a,b]=s.split('/').map(BigInt);return mm(mod(Number(a%BigInt(prime))),inv[mod(Number(b%BigInt(prime)))]);};
const witness=['758126157834309696046735880228289912737/13426268731226027376432109977600','3923227274782391432511689105217967974187463792792547010111/13433305691596044751108982451691859292202290512257178077728256384080','2425664614217790250501401110679290266118547077512009/98125073643452202034925278276205062866210937500000000000000000'].map(strmod);

function padd(A,B){return Array.from({length:Math.max(A.length,B.length)},(_,i)=>mod((A[i]??0)+(B[i]??0)));}
function pmul(A,B){let C=Array(A.length+B.length-1).fill(0);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=mod(C[i+j]+mulm(A[i],B[j]));return C;}
function val(A,t){return A.reduceRight((a,b)=>mod(a*t+b),0);}
let node=Array.from({length:47},(_,j)=>j+1), NN=[[],[],[]], start=Date.now();
for(let t of node){
 let A=evalG(t),q=[t,mod(55+25*t),t],L=mod(84+44*t);
 for(let j=0;j<3;j++)NN[j].push(mm(A[j],pw(q[j],25),pw(L,23)));}
function interp(Y){let R=[0];for(let i=0;i<node.length;i++){let H=[1],d=1;
for(let j=0;j<node.length;j++)if(i!==j){H=pmul(H,[mod(-node[j]),1]);d=mulm(d,mod(node[i]-node[j]));}
R=padd(R,H.map(c=>mm(c,Y[i],inv[d])));}return R;}
const PG=NN.map(interp);
let checks=[49,58,137].map(t=>{let u=evalG(t),L=mod(84+44*t);return PG.every((R,j)=>val(R,t)===mm(u[j],pw(j===1?55+25*t:t,25),pw(L,23)));});
function gres(P,a,b){let res=[];
for(let i=0;i<2;i++){
 let [c,d,r]=i?a:b,[e,f,m]=i?b:a, z=mm(mod(-c),inv[d]),Q=serPow(mod(e+f*z),f,-m,r-1),total=0;
 for(let j=0;j<r;j++){
  let Taylor=0;for(let k=j;k<P.length;k++)Taylor=mod(Taylor+mm(P[k],bi(k,j),pw(z,k-j)));
  total=mod(total+mulm(Taylor,Q[r-1-j]));
 }res.push(mm(total,pw(d,-r)));}
return res;}
let residues=PG.map((P,j)=>gres(P,[j===1?55:0,j===1?25:1,25],[84,44,23]));
// order in gres: L-root then t/root J
if(residues.some(R=>mod(R[0]+R[1])))throw Error('residue sum');
function gcd0(a,b){return b?gcd0(b,a%b):Math.abs(a);}
function facrat(a,b){let out=new Map();for(let [v,sg]of [[Math.abs(a),1],[Math.abs(b),-1]]){let k=v;for(let p=2;p<=k;p++)while(k%p===0){out.set(p,(out.get(p)??0)+sg);k/=p;}}return [...out].filter(([,n])=>n);}
text({residues,checks,elapsed:Date.now()-start});
```

