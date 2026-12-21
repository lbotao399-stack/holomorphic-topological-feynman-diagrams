# Four-edge signed W6 endpoint: exact log/dilog formula and nonzero weight-two symbol

Scope: integrate x=t02, y=t12, z=t23, t=t03 on the direct unsplit Brown order; fix all other physical resistances one except t06=2, including r=t04=1 and mark t01=1. Full frozen signed six-factor forest numerator, with 1/11 normalization. This is a definite nondegenerate outside slice, not the full period. It has a provably nonzero **formal antisymmetric weight-two symbol**. That detects a nontrivial dilog part of this endpoint expression modulo rational terms, logs, products of logs and ζ2, and does not assert numerical transcendence or independence of particular dilog values.

## Exact rational functions and endpoint formula

Use the actual forest polynomial F of period_w6_unsplit_second_endpoint_and_third_alphabet.md. For t retained, put L=52+32t, J=34+19t, K=34+21t, E=34+69t, W=Lz+50t, V=Ly+W+J. Then U=A+xB with B=V and LA=−W²+(W+2t)V. Expand L^24 F²=Σ_(n,j) x^n V^j E_(n,j)(W,t) using the exact six forest factors. Explicitly one can generate it by substituting y=(V−W−J)/L,z=(W−50t)/L in each multiaffine factor and multiplying that factor by L² before multiplying all factors and squaring. Every E coefficient has total degree in (V,W,t) ≤36 after reattaching its V power; the stronger three-star support proves the earlier W-residue cancellation.

Set k_n=n!(12−n)!/(11·13!) and s_n=k_n/L^(12+n). After integrating x, the full y 1-form is Σ_(n,j) s_n E_(n,j)(W,t) V^j [−W²+(W+2t)V]^(n−13) dV/V^(n+1). This is the actual exact signed linear combination. Integrate the finite partial fractions in V from V₀=W+J to ∞ as follows; these formulas specify the rational endpoint coefficients without listing large expanded polynomials:

* At the B pole V=0, for each 0≤v≤n−j set h=n+1−j−v and
  c_B=s_n E_(n,j)(−1)^(13−n) binom(12−n+v,v)(W+2t)^v W^(-2(13−n+v)).
  If h≥2 add c_B(V₀)^(1−h)/(h−1) to R(W,t). If h=1 add −c_B to Λ(W,t).
* At the A pole use U'=−W²+(W+2t)V and lower endpoint U'₀=KW+2tJ. For 0≤v≤11−n set h=13−n−v and
  c_A=s_n E_(n,j)(W+2t)^(n−j) binom(j−n−1,v) W^(2(j−n−1−v)).
  Add c_A(U'₀)^(1−h)/(h−1) to R. Generalized binomial coefficients are the ordinary integer binomial expansion, including negative upper index.

Their total is R+Λ log[(W+J)(W+2t)/(KW+2tJ)]. Earlier cancellation proves Λ has a rational primitive V₁ chosen to vanish at infinity (only W=0 higher poles). Put D=R−V₁∂_W log[(W+J)(W+2t)/(KW+2tJ)]. The third output (using dz=dW/L) is exactly
f₃(t)=R₃(t)+G₁(t)log g₁(t)+G₂(t)log g₂(t)+G₃(t)log g₃(t),
with g₁=26K/(17L), g₂=EK/(34Lt), g₃=26E/(17L), and
G₁=−Res_(W=−2t) D/L,
G₂=−Res_(W=−J) D/L,
G₃=−V₁(50t,t)/L.
Here R₃ is the rational higher-pole endpoint of D/L at W=50t: a coefficient c_h/(W−a)^h, h≥2, contributes c_h(50t−a)^(1−h)/(L(h−1)). The residue at W=0 vanishes **globally** for this slice; near W=0 and t>0, A=(2t V)/L and B=V at W=0, positive uniformly on the original x,y ray domain, and the whole x,y integral is analytic in W there (use compact affine denominators and F's degree≤5 in each x,y). The log argument equals one there, so D differs from an analytic function by the derivative of a meromorphic V₁ log and has zero residue. The simple residues thus give the two log ratios relative to the fourth pole −2tJ/K. This also explains why no hidden W=0 log is omitted.

Now let r_(i,a) denote the residue of G_i at t=−a. In the present fixture G₁,G₃ have possible poles only t=0 and −l, l=13/8; G₂ only −j and −l, j=34/19. Subtract these simple terms and integrate the residual higher poles to a rational primitive V_i(t), decaying at infinity. Decompose each g_i=c_i Π_b(t+b)^d_(ib):
```
i        c_i           (b, d)
1        26·21/(17·32) (34/21,+1),(13/8,−1)
2        69·21/(34·32) (34/69,+1),(34/21,+1),(13/8,−1),(0,−1)
3        26·69/(17·32) (34/69,+1),(13/8,−1)
```
All b are nonnegative. A compact exact fourth endpoint sum is
FP₀^∞ [ P_rat(t) + Σ_i V_i(t) log g_i(t) ]
+ Σ_(i,a) r_(i,a) [log(c_i) E(a) + Σ_b d_(ib) K(a,b)].
Here P_rat is any rational/log primitive of R₃−Σ_i V_i g_i'/g_i obtained by ordinary partial fractions in the proved fourth affine alphabet, E(a)=−log a for a>0 and E(0)=0, and
K(a,b)=−½log²a−Li₂(1−b/a) for a>0,
K(0,b)=½log²b+ζ2 for b>0, K(0,0)=0.
These are the ordinary common-cutoff finite parts of ∫dt/(t+a) and ∫log(t+b)dt/(t+a). For a>0 use the substitution a/(t+a); for a=0 use −Li₂(−t/b) and its inversion asymptotic. All rational primitives and boundary expressions use the same cutoffs before taking limits. This is an exact log/dilog endpoint formula with rational coefficients prescribed by finite polynomial/coefficient and residue operations, rather than a numerical fit or expanded decimal approximation.

Finiteness at this fixed positive outside slice follows from the convergent original positive full coefficient and polynomial evaluation control, not from hoping separately divergent partial fractions are integrable: on a compact outside box around the chosen base, U differs from its central value by uniform positive monomial factors and r stays bounded below. The finite-degree outside polynomial F evaluated at the center is bounded in square by a fixed L² reproducing-kernel constant times its average square on that box (pointwise in the four inside variables). Integrate and use absolute convergence of the original positive form. Thus the common FP of all assembled terms equals the actual convergent slice. No finite-part replacement of a divergent physical amplitude is being made.

## Exact nonzero symbol certificate without enormous expanded coefficients

For arithmetic work over Q, t-cleared G₁,G₃ have denominator dividing L²³t²⁵, G₂ denominator dividing L²³J²⁵. Bounds: in R_A, W=−2t makes KW+2tJ=−4t²; taking the W residue of a term with j>n requires derivative degree j−n−1, so its t pole order is at most 24−2n≤24. In R_B the W=−J residue order is at most 24−2j≤24. The rational primitive V₁ costs at most order 25 in 1/W, and supplies the stated t or J bound. The L exponent is ≤23 after outside division. Since E_(n,j) grows at most as t^(36−j) when W∝t, each G_i is O(t^-2); substitute the displayed residue formula (the derivative in W reduces scaling by its derivative order) to see the bound termwise. Therefore each numerator over its fixed degree-48 denominator is a polynomial of degree **≤46**. Exact interpolation at 47 points is sufficient, and all formulas reduce over the prime 65521: cleared coefficients and the relevant rational root evaluations have only unit constants there. No floating approximation is used.

The attached executable computes the actual normalized forest factors mod 65521, evaluates G₁,G₂,G₃ by finite series residue formula, interpolates the three degree≤46 numerators, verifies three off-grid points, and independently reproduces the exact earlier t=1 log coefficients modulo that prime. The pair of residues [at −13/8, then at 0 or −34/19 respectively] is exactly
G₁: [10552,54969], G₂: [46836,18685], G₃: [8133,57388] mod 65521.
The two residues of each sum to zero as one expects from O(t^-2).

The antisymmetric weight-two symbol receives contributions only from −Li₂(1−b/a) when a,b>0 and a≠b. Its corresponding tensor wedge is (b/a)∧(1−b/a) with multiplier r_(i,a)d_(ib); rational terms, ζ2 and products of logs have no such antisymmetric part. At the prime wedge **17∧23**, the only contribution is from b=34/69,a=13/8 in G₂ and G₃; b/a=272/897 and 1−b/a=625/897. Its coefficient is −(46836+8133)=**10552≠0 mod 65521**. Thus the actual signed numerator has a nonzero fourth weight-two component in the formal endpoint symbol. This is a modular rational certificate, not numerical linear-independence fitting; no assertion about numerical irrationality of the result is implied.

Exact finite-field symbol replay (standalone JS set text=console.log):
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
 addN(M,code,mod(b0*(T.includes(5)?2:1)));}
return [...M].filter(z=>z[1]);}
let FS=[...pairs.map(a=>raw(a,[SP,SM])),raw([3],[SP])],mom=Array.from({length:11},(_,n)=>mm(fac[n],fac[12-n],inv[11],inv[fac[13]]));
function coeffE(t,l,J){
 let FT=FS.map(P=>{let Z=new Map();for(let [k,b] of P){let [x,y,z,T]=[1,2,4,8].map(v=>Number(Boolean(k&v))),g=mm(b,pw(t,T),pw(l,2-y-z));
 for(let [i,a]of y?[[0,mod(-J)],[1,prime-1],[64,1]]:[[0,1]])
 for(let [j,b]of z?[[0,mod(-50*t)],[1,1]]:[[0,1]])addN(Z,4096*x+i+j,mm(g,a,b));}return [...Z].filter(e=>e[1]);});
 let F=FT.reduce(times),U=times(F,F),E=new Map();
 for(let [k,v]of U){let n=Math.floor(k/4096),j=(k>>6)&63,w=k&63,key=16*n+j;
 if(!E.has(key))E.set(key,Array(25).fill(0));E.get(key)[w]=v;}
 return [...E].map(([q,e])=>[Math.floor(q/16),q%16,e]);
}
function serPow(a,b,e,d){return Array.from({length:d+1},(_,i)=>mm(bi(e,i),pw(a,e-i),pw(b,i)));}
function mulSer(A,B,n){let C=Array(n+1).fill(0);for(let i=0;i<=n;i++)for(let j=0;j+i<=n;j++)C[i+j]=mod(C[i+j]+mulm(A[i],B[j]));return C;}
function evalG(t){
 let L=mod(52+32*t),J=mod(34+19*t),K=mod(34+21*t),t2=mod(2*t),wA=mod(-2*t),wB=mod(-J),w0=mod(50*t);
 let cacheA=new Map(),cacheB=new Map(),cacheV=new Map();function Eshift(e,w,max){let u=Array(max+1).fill(0);for(let i=0;i<=max;i++)for(let j=i;j<e.length;j++)if(e[j])u[i]=mod(u[i]+mm(e[j],bi(j,i),pw(w,j-i)));return u;}
 let RA=0,RB=0,Va=0,Vb=0,V0=0;
 for(let [n,j,e] of coeffE(t,L,J)){
  let sc=mm(mom[n],pw(L,-12-n));if(j>n){
   let r0=j-n-1,ee=Eshift(e,wA,r0);
   for(let v=0;v<=11-n;v++){let r=12-n-v,ex=2*(j-n-1-v),v0=mod(K*wA+2*t*J);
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
 let A=evalG(t),q=[t,mod(34+19*t),t],L=mod(52+32*t);
 for(let j=0;j<3;j++)NN[j].push(mm(A[j],pw(q[j],25),pw(L,23)));}
function interp(Y){let R=[0];for(let i=0;i<node.length;i++){let H=[1],d=1;
for(let j=0;j<node.length;j++)if(i!==j){H=pmul(H,[mod(-node[j]),1]);d=mulm(d,mod(node[i]-node[j]));}
R=padd(R,H.map(c=>mm(c,Y[i],inv[d])));}return R;}
const PG=NN.map(interp);
let checks=[49,58,137].map(t=>{let u=evalG(t),L=mod(52+32*t);return PG.every((R,j)=>val(R,t)===mm(u[j],pw(j===1?34+19*t:t,25),pw(L,23)));});
function gres(P,a,b){let res=[];
for(let i=0;i<2;i++){
 let [c,d,r]=i?a:b,[e,f,m]=i?b:a, z=mm(mod(-c),inv[d]),Q=serPow(mod(e+f*z),f,-m,r-1),total=0;
 for(let j=0;j<r;j++){
  let Taylor=0;for(let k=j;k<P.length;k++)Taylor=mod(Taylor+mm(P[k],bi(k,j),pw(z,k-j)));
  total=mod(total+mulm(Taylor,Q[r-1-j]));
 }res.push(mm(total,pw(d,-r)));}
return res;}
let residues=PG.map((P,j)=>gres(P,[j===1?34:0,j===1?19:1,25],[52,32,23]));
// order in gres: L-root then t/root J
if(residues.some(R=>mod(R[0]+R[1])))throw Error('residue sum');
function gcd0(a,b){return b?gcd0(b,a%b):Math.abs(a);}
function facrat(a,b){let out=new Map();for(let [v,sg]of [[Math.abs(a),1],[Math.abs(b),-1]]){let k=v;for(let p=2;p<=k;p++)while(k%p===0){out.set(p,(out.get(p)??0)+sg);k/=p;}}return [...out].filter(([,n])=>n);}
const af=[[13,8],[34,19]],k0=[34,21],l0=[13,8],e0=[34,69];
const ls=[[[k0,1],[l0,-1]],[[e0,1],[k0,1],[l0,-1]],[[e0,1],[l0,-1]]];
let wedge=new Map();
for(let i=0;i<3;i++)for(let h=0;h<2;h++){if(h===1&&i!==1)continue;let [A0,A1]=af[h],r=residues[i][h];
 for(let [[B0,B1],eps]of ls[i]){let p=B0*A1,q=B1*A0;if(p===q)continue;let U=facrat(p,q),V=facrat(q-p,q);
  for(let [a,x]of U)for(let [b,y]of V)if(a!==b){let k=a<b?a+','+b:b+','+a;wedge.set(k,mod((wedge.get(k)??0)+eps*(a<b?1:-1)*x*y*r));}
 }}
text({residues,checks,wedge:[...wedge].filter(z=>z[1]),elapsed:Date.now()-start});

```
