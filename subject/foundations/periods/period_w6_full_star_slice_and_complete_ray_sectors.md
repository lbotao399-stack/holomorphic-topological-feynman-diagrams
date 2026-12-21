# Complete signed three-arm W6 slice and all node-ray direction sectors

Scope: unsplit positive W6 coefficient, star arms (x,y,z)=(02,12,23) all integrated over (0,∞). Fix **every** other resistance to one except t06=2 (so physical mark01=1 and r=t04=1). This computes a true eight-parameter outside slice, not a single radial or angular ray, with the full signed six-factor forest numerator and the 1/11 normalization. It also computes the sum over all angular node-ray sectors by equality of the complete absolutely convergent integrals. It does not provide termwise dilog primitives for isolated T sectors.

## Exact result and nontrivial weight-one component

The exact complete slice is R₀+c₁ log(715/714)+c₂ log(5665/2856)+c₃ log(6358/1869), with
```
R₀ = -34154456584031010090534662351669250567393645780249185733284984021307447996580145758614484823122540323794728366220611910787208933605658673/
      432178737124206144708973155192043566483508910382117440267280210072916621389072693492322919416036739945411682128906250000000000000000000
c₁ = 758126157834309696046735880228289912737/13426268731226027376432109977600
c₂ = 3923227274782391432511689105217967974187463792792547010111/
     13433305691596044751108982451691859292202290512257178077728256384080
c₃ = 2425664614217790250501401110679290266118547077512009/
     98125073643452202034925278276205062866210937500000000000000000.
```
The directed exact enclosure is **[14723946378311794776715054,14723946378311794776715055]/10^36**, using 140-term rational atanh tails. Cancellation is substantial; no fitted coefficients or floating integration are used. The log combination is nonzero: prime 13 occurs in 715/714 and not the other two arguments, with nonzero rational coefficient. Clearing rational coefficient denominators and multiplicative uniqueness of prime factorization excludes rational-log cancellation. In fact the slice is transcendental: multiplying its nonzero log combination by a common coefficient denominator gives the real logarithm of a positive rational number other than one; the Hermite–Lindemann theorem excludes a nonzero algebraic logarithm of such a number. Adding back the rational part preserves transcendence. This statement is about the pinned slice, not a claim of a weight-two component or of transcendence of the full period.

## Independent exact Cartesian endpoint evaluation

At this fixture U=34+103x+52y+55z+84(xy+xz+yz). Use W=84z+50, V=84y+84z+103, so U=A+xB with A=[−W²+(W+2)V]/84 and B=V. The forest enumerator substitutes y=(V−W−53)/84, z=(W−50)/84 directly into the actual product F. Each single factor is multiaffine in y,z, so scaling each by 84² gives integer coefficients before multiplying six factors and squaring. Let E_n,j(W) be the coefficients of x^n V^j in this scaled F².

Integrate x by the exact affine beta rule. The resulting y 1-form for each x-degree n is
Σ_j [n!(12−n)!/(11·13!·84^(12+n))] E_n,j(W) V^j dV / {V^(n+1)[−W²+(W+2)V]^(13−n)}.
The V poles are 0 and W²/(W+2), and the real lower endpoint is V=W+53. For the zero pole expand the second denominator in V. For the other pole set A'=−W²+(W+2)V and expand (A'+W²)^(j−n−1) at A'=0; its lower endpoint is 106+55W. The h≥2 pole integrals give the rational part R(W), and the simple residues give L(W) log K(W), K=(W+53)(W+2)/(106+55W). This explicit construction independently reproduces both previously computed rational and logarithmic second-stage coefficients at z=1 (W=134).

The already proved exact third cancellation is used concretely: the W^-1 coefficient in L is zero, allowing a rational primitive V₀ with V₀(∞)=0. Integrate W from 50 to infinity with dW/84, taking the boundary −V₀(50)log K(50), and apply partial fractions to R−V₀ K'/K. A common polynomial pole denominator is W^25(W+53)^10(W+2)^10(106+55W)^12. The actual exact signed numerator at this step has degree 53 (denominator degree 57), and the four simple residues sum to zero; the W=0 residue itself is zero in this fixture. The remaining three normalized log endpoint factors reduce to the two dimensionless ratios 715/714 and 5665/2856 after factoring the common 2856/55 from the logarithms. The third log is the explicit boundary K(50)=6358/1869. All other contributions are the rational endpoint R₀.

## Complete angles and equality of all ray sectors, including endpoints

Use the node (α*,β*,γ*)=(2,53,50)/105 and write α=α*+hY, β=β*+Y, γ=γ*−(1+h)Y. On the positive conic sheet k²=13728h²+11136h+11433 choose the rational vertex point h₀=2/53, k₀=5775/53, and slope parameter T=(k−k₀)/(h−h₀), with the tangent value at h=h₀. The positive conic branch is strictly convex (positive determinant of its quadratic form), so the secant slope is strictly increasing in h, with limits −sqrt(13728),+sqrt(13728). This proves the T interval covers every finite direction exactly once, before signed Y is used. The rays through the three vertices, in increasing h, are h=−103/53,−1/26,2/53 and have slopes T=−48,52,3072/55 respectively (last is the tangent). Let
Y_α=−2/(105 h),  Y_β=−53/105,  Y_γ=50/[105(1+h)],
using only the active finite endpoints in each sector. The entire angular domain decomposes into the following four sectors, each split at Y=0 for the absolute Jacobian |Y h'(T)|:
```
T interval                  lower Y     upper Y
(-sqrt(13728), -48)          Y_γ         Y_α
(-48, 52)                    Y_β         Y_α
(52, 3072/55)                Y_β         Y_γ
(3072/55, sqrt(13728))       Y_α         Y_γ
```
These bounds follow by intersecting the three affine positivity inequalities; the cut directions and the missing horizontal direction are measure zero. At an ordinary direction the ray ends on an open side and the radial law has positive quadratic coefficient there. At a vertex direction, the radial law can degenerate but the **original positive density** is integrable over the whole star slice: for fixed positive outside variables the same cotree moment/fibre bounds used in the previous star calculation apply, and the directed rational endpoint above also gives a finite exact evaluation. Thus no vertex sector is silently truncated. Nonnegative Tonelli and the exact change of variables identify the complete eight signed-orientation Y/T sectors (using positive physical Jacobian) with the Cartesian integral just evaluated. In this precise definite-integral sense all apparent dilog terms of the ray representation reduce collectively to the displayed logs. This does not assert that any individual sector integral is log-only or that a direct T antiderivative has been computed.

Exact standalone forest, rational endpoint and enclosure checker (set text=console.log):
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

let F0=[...pairs.map(ef=>forest(ef,[SP,SM])),forest([3],[SP])].reduce(mulZ),F2=mulZ(F0,F0);
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;let lc=1n;for(let j=1n;j<=27n;j++)lc=lc*j/g(lc,j);
const S0=11n*facts[13]*84n**22n*lc;
function BI(n,k){return n>=0?b(n,k):(k%2?-1n:1n)*b(-n+k-1,k);}
let RR=new Map(),LL=new Map(),VV=new Map();
function rt(w,h,k,j,v){let key=[w,h,k,j].join(',');RR.set(key,(RR.get(key)??0n)+v);}
for(let [i,val]of F2){
 let n=Math.floor(i/4096),j=Math.floor(i/64)%64,w=i%64, g0=facts[n]*facts[12-n]*84n**BigInt(10-n)*val;
 // B pole U=0
 for(let v=0;v<=n-j;v++){
  let h=n+1-j-v, x=g0*((13-n)%2?-1n:1n)*b(12-n+v,v);
  let k=w-2*(13-n+v);
  if(h>=2)rt(k,v,1-h,0,x*(lc/BigInt(h-1))); else{
   // L = minus residue, and later divide by common scale S0
   let a= -x*lc;for(let d=0;d<=v;d++)addM(LL,k+d,a*b(v,d)*2n**BigInt(v-d));}
 }
 // A pole V=0
 for(let v=0;v<=11-n;v++){
   let h=13-n-v,x=g0*BI(j-n-1,v);if(x)rt(w+2*(j-n-1-v),n-j,0,1-h,x*(lc/BigInt(h-1)));
 }
}
if(LL.get(-1))throw Error('L residue');
for(let [j,v]of LL)if(v){if(v%BigInt(j+1))throw Error('primitive denominator');VV.set(j+1,v/BigInt(j+1));}
for(let [j,v]of VV)if(v){rt(j,0,-1,0,-v);rt(j,-1,0,0,-v);rt(j,0,0,-1,55n*v);}
function pmI(A,B){let C=Array(A.length+B.length-1).fill(0n);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]+=A[i]*B[j];return C;}
const P=[[[2n,1n]],[[53n,1n]],[[106n,55n]]];
const pcs=[[2n,1n],[53n,1n],[106n,55n]].map(p=>{let S=[[1n]];for(let k=1;k<=40;k++)S.push(pmI(S.at(-1),p));return S;});
const ex=[25,10,10,12],Q=Array(ex.reduce((a,b)=>a+b,0)+27).fill(0n);
for(let [k,v]of RR)if(v){let z=k.split(',').map(Number).map((j,i)=>j+ex[i]);if(z.some(j=>j<0))throw Error('common denominator'+k);let p=pmI(pmI(pcs[0][z[1]],pcs[1][z[2]]),pcs[2][z[3]]);for(let j=0;j<p.length;j++)Q[j+z[0]]+=v*p[j];}
while(Q.length>1&&!Q.at(-1))Q.pop();if(Q.length>ex.reduce((a,b)=>a+b,0)-1)throw Error('infinity degree');
const zf=[[0n,1n],[2n,1n],[53n,1n],[106n,55n]],rat=(i,j)=>F(i,j),powN=(z,n)=>n>=0?pow(z,n):div(O,pow(z,-n));
function pp(A,B,k){let C=Array(k).fill(Z);for(let i=0;i<A.length;i++)for(let j=0;i+j<k&&j<B.length;j++)C[i+j]=add(C[i+j],mul(A[i],B[j]));return C;}
function partial(j){let c=F(-zf[j][0],zf[j][1]),d=ex[j],P0=Array.from({length:d},(_,i)=>Q.slice(i).reduce((s,v,k)=>add(s,mul(F(v*b(i+k,i)),pow(c,k))),Z));
 P0=P0.map(v=>div(v,F(S0*zf[j][1]**BigInt(d))));
for(let k=0;k<4;k++)if(k!==j){let [a,e]=zf[k],v=add(F(a),mul(F(e),c));let T=Array.from({length:d},(_,i)=>mul(F(BI(-ex[k],i)*e**BigInt(i)),powN(v,-ex[k]-i)));P0=pp(P0,T,d);}
return {c,coeff:P0.reverse()};}
let out=ex.map((_,j)=>partial(j)),rat0=Z;for(let {c,coeff} of out)for(let h=2;h<=coeff.length;h++)rat0=add(rat0,div(coeff[h-1],mul(F(h-1),pow(sub(F(50),c),h-1))));
if(out.reduce((s,p)=>add(s,p.coeff[0]),Z)[0])throw Error('residues sum');
let V0=[...VV].reduce((s,[k,v])=>add(s,mul(F(v,S0),powN(F(50),k))),Z);
let final={rational:div(rat0,F(84)).join('/'),logs:out.map(({c,coeff})=>[sub(F(50),c).join('/'),div(mul(F(-1),coeff[0]),F(84)).join('/')]),boundary:['6358/1869',div(mul(F(-1),V0),F(84)).join('/')],sparseTerms:RR.size,denominatorExponents:ex,numeratorDegree:Q.length-1};
text(final);

function evalR(S,w){return [...S].reduce((a,[k,v])=>add(a,mul(F(v,S0),powN(w,k))),Z);}
let cr=Z;for(let [key,v]of RR)if(v){let [w,h,k,j]=key.split(',').map(Number),w0=F(134);cr=add(cr,mul(mul(mul(F(v,S0),powN(w0,w)),powN(F(136),h)),mul(powN(F(187),k),powN(F(7476),j))));}
let L0=evalR(LL,F(134)),VP=evalR(VV,F(134));
let KP=add(add(F(1,187),F(1,136)),F(-55,7476));
let R0=add(cr,mul(VP,KP));
let ckL=L0.join('/')==='-5992561866390729246221265460897074991/2613311295224087614562220911669926842320394148776960',
ckR=R0.join('/')==='24610064017827766099569861607236420774798384857215445098130308104879435486689973431/8603345384346327254502761267043472177772858644038712455240583326946152445013625711263447796940800';
if(!ckL||!ckR)throw Error('second exact sample cross-check');
let LX=out.slice(1,3).map(({c,coeff})=>[div(sub(F(50),c),sub(F(50),out[3].c)),div(mul(F(-1),coeff[0]),F(84))]);LX.push([F(6358,1869),div(mul(F(-1),V0),F(84))]);
function logBounds(x){let z=div(sub(x,O),add(x,O)),s=Z;for(let j=0;j<140;j++)s=add(s,mul(F(2,2*j+1),pow(z,2*j+1)));let e=div(mul(F(2,281),pow(z,281)),sub(O,pow(z,2)));return[s,add(s,e)];}
let [lo,hi]=[div(rat0,F(84)),div(rat0,F(84))];
for(let [x,c]of LX){let [L,U]=logBounds(x);lo=add(lo,mul(c,c[0]>=0n?L:U));hi=add(hi,mul(c,c[0]>=0n?U:L));}
let sc=10n**36n;
if(lo[0]<=0n)throw Error('star value positive bracket');
text({compressedLogs:LX.map(([x,c])=>[x.join('/'),c.join('/')]),cross:[ckR,ckL],numeric:[String(lo[0]*sc/lo[1]),String((hi[0]*sc+hi[1]-1n)/hi[1])],scale:String(sc)});
```
