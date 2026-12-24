# Node-ray angular order: rational endpoints and exact first-ray logarithm reduction

Scope: the exact fully signed three-arm radial fibre of the W6 deletion/projector on unsplit W6, fixed other resistances and physical gauge 01. This uses the angular conic node instead of fixing β as the first angular parameter. It avoids the fixed-β endpoint quartic of the [fixed-projection result](period_w6_radial_angular_rationalization_and_endpoint_obstruction.md). The ray Y integration is rational/logarithmic, the remaining direction T is at most dilogarithmic in this representation. No claim of necessary angular weight two or a new stronger global weight bound: the independent Cartesian three-arm order already has weight ≤1 after all three arm integrations.

## Physical sectors and endpoint bounds

Write (α,β,γ)=(α*,β*,γ*)+Y(h(T),1,−1−h(T)), s=Y k(T), with the rational conic functions h,k constructed in the earlier note. Here s is allowed its signed value; switching its sign interchanges the two radial poles and leaves the full radial readout unchanged. On patches choose k>0 to parametrize each real h once. For fixed T each angular positivity condition α_i>0 is linear in Y. If d_i is its component of (h,1,−1−h), then the lower endpoint is the largest −α_i*/d_i among d_i>0, and the upper endpoint is the smallest among d_i<0. A zero d_i just imposes positivity of the corresponding node coordinate. Discard directions with no nonempty interval, and cut at Y=0 if included. The cut points in T (poles, signs, equal endpoints, Jacobian signs) are zeros or poles of rational functions and hence finite algebraic constants at fixed outside data, with standard separate patches at infinity. On each open sector every endpoint is a specified rational function of T. The absolute angular Jacobian is |Y h'(T)|. The omitted β=β* direction and the vertex ray directions are angular measure zero, not discarded finite pieces of the integral.

At generic Y endpoints the ray meets an open side with two star arms positive, so A>0, and the radial density has integrable uniform λ power on local compact Y intervals. At a direction through a simplex vertex A=0 may occur; it is an improper T endpoint and convergence is that of the original full positive period by Tonelli, not separate bounds on singular master terms. At Y=0 the discriminant vanishes, but q remains strictly positive on the positive λ ray and the actual integrated radial polynomial is continuous/analytic across the repeated root wherever this is a physical endpoint. Combined limits are always taken before separating summands.

## Full signed Y alphabet and cancellation of Y weight two

Along a direction, B=B*+b(T)Y, s=k(T)Y and define P±=B±s, affine in Y. Since A=(B²−s²)/(4C), the radial quadratic factors exactly as C(1+P+λ/(2C))(1+P−λ/(2C)). Its λ poles are a=−2C/P+ and b=−2C/P−. Thus the real radial fibre is R(Y,T)+L(Y,T) log(P+/P−), with a rational part R, and the possible Y singular factors all belong to **Y, P+, P−**. These are genuine linear-letter functions over the rational T field; F's signed polynomial coefficients introduce no denominator. On the physical interior P± are positive, so the log is anchored to its real branch.

A stronger cancellation holds for the logarithmic part. With full radial numerator Σ_n e_n(Y) λ^n = (r/11)λ² F(λ,Y)², each e_n has Y-degree at most n−2, by homogeneity in the three arms. Expanding the residue at a gives, for each 0≤j≤min(n,13), a constant times
e_n(Y) P+^(13−n) P−^(13−j) / s^(27−j).
This follows by taking the coefficient of (λ−a)^13 after factoring the two linear q factors, or directly using (1+P−a/(2C))=2s/P+. The residue calculated at the other λ pole is −L, because the full rational λ integrand decays O(λ^-4). Therefore either expression can be used at a root of the other's P, and L has no finite poles except Y=0: P+ and P− have no common zero as B*>0 and k≠0. For a generic direction all affine factors have their expected degrees, and the numerator power count gives L=O(Y^-3). At an exceptional zero slope one may use the expression associated to the other affine P (or take the limit). The rational Y-log coefficient in the measure, ±Y h'(T)L on each signed sector, thus has O(Y^-2) decay and only possible finite pole at Y=0. It has **no simple residue**, hence a rational primitive. Integrate its product with log(P+/P−) by parts; the remaining integrand is rational in Y. The rational part is integrated by ordinary affine partial fractions. Combined endpoint values are rational/logarithmic functions of T (all Y endpoints are rational); no weight-two word is added by Y. Logs of rational T arguments integrated against rational T kernels produce at most dilogarithms, without simultaneous β-endpoint radicals.

## Nondegenerate signed ray replay

At the pinned outside fixture all other resistances one except t06=2, choose h=−7/2,k=375, which contains the earlier angular fixture at Y=−8/105. The node is (2,53,50)/105 and the explicit ray runs from Y=−4/21 (γ=0) to Y=4/735 (α=0), both open sides. The linear factors are P+=272/5+204Y and P−=272/5−546Y. The actual signed F from six independent incidence-forest factors is substituted exactly. Bring the full radial log coefficient from the a-pole to common denominator Y^27 P+^11. Exact polynomial division cancels the **entire P+^11** and leaves a numerator of degree exactly 24 over Y^27. Therefore YL has no simple Y pole, verified on the actual signed polynomial in addition to the global degree proof. At Y=−8/105, the reduced nonzero residue matches the previously independently computed full signed radial logarithmic coefficient exactly:
46242497642364451265212768718961704313/20980834960937500000000000000000000000000000.
So Y weight cancellation does not come from suppressing the radial logarithm. Neither full symbolic T integration nor identification of any final special value is performed.

Independent exact ray residue replay (standalone JavaScript set text=console.log):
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


const ep={1:[F(2,105),F(-7,2)],6:[F(53,105),O],7:[F(50,105),F(5,2)]}, pairs=[[6,1],[7,2],[10,4],[11,5],[8,9]];
function pm(A,B){let C=Array(A.length+B.length-1).fill(Z);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)C[i+j]=add(C[i+j],mul(A[i],B[j]));return tr(C);}
function tr(C){while(C.length>1&&!C.at(-1)[0])C.pop();return C;}
function pa(A,B){return tr(Array.from({length:Math.max(A.length,B.length)},(_,j)=>add(A[j]??Z,B[j]??Z)));}
function sc(A,w){return A.map(v=>mul(v,w));}
function forest(ef,Q){let R=Array.from({length:3},()=>[Z]);
for(let S of choose(idx.filter(x=>!ef.includes(x)),6-ef.length)){let V=S.map(j=>vvs[j]),a=idet([...V,...ef.map(j=>vvs[j])]);if(!a)continue;let b=a*idet([...V,...Q]);if(!b)continue;
 let k=0,P=[F(b)];for(let e of idx)if(!S.includes(e)&&!ef.includes(e)){if(ep[e]){k++;P=pm(P,ep[e]);}else if(e===5)P=sc(P,F(2));}
 R[k]=pa(R[k],P);}
 while(R.length>1&&R.at(-1).length===1&&!R.at(-1)[0][0])R.pop();return R;}
function mult(A,B){let R=Array.from({length:A.length+B.length-1},()=>[Z]);for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)R[i+j]=pa(R[i+j],pm(A[i],B[j]));return R;}
function bi(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a;}
let Fs=[...pairs.map(ef=>forest(ef,[SP,SM])),forest([3],[SP])].reduce(mult), N=[[Z],[Z],...mult(Fs,Fs)].map(x=>sc(x,F(1,11)));
const C0=F(34),pp=[F(272,5),F(204)],mm=[F(272,5),F(-546)], k=F(375),powers=L=>{let A=[[O]];for(let j=1;j<=27;j++)A.push(pm(A.at(-1),L));return A;};
let P=powers(pp),M=powers(mm),nn=[Z];
for(let n=2;n<N.length;n++)for(let j=0;j<=Math.min(n,13);j++){
 let coeff=div(mul(F((n%2?1n:-1n)*bi(n,j)*bi(26-j,13-j)),pow(mul(F(2),C0),n-j)),mul(pow(mul(F(4),C0),13-j),pow(k,27-j)));
 let w=pm(pm(N[n],P[24-n]),M[13-j]), z=Array(j).fill(Z).concat(sc(w,coeff));nn=pa(nn,z);}
function quotient(A,B){let Q=Array(A.length-B.length+1).fill(Z),R=A.slice(),d=B.length-1;for(let n=A.length-1;n>=d;n--){let h=div(R[n],B[d]);Q[n-d]=h;for(let j=0;j<=d;j++)R[n-d+j]=sub(R[n-d+j],mul(h,B[j]));}if(R.some(v=>v[0]))throw Error('unremoved P+');return tr(Q);}
let LL=quotient(nn,P[11]),Y=F(-8,105),v=div(LL.reduceRight((s,c)=>add(mul(s,Y),c),Z),pow(Y,27));
let match=v.join('/')==='46242497642364451265212768718961704313/20980834960937500000000000000000000000000000';
if(!match)throw Error('radial log residue replay');
text({wholeDenom:'Y^27',numeratorDegree:LL.length-1,match,logCoefficient:v.join('/')});
```
