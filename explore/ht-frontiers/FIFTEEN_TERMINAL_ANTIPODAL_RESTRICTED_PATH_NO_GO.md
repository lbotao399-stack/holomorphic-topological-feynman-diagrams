# N15 restricted connecting path: an exact directed cube-cover no-go

The three inactive groups have shapes (1/2,1,11/2), slopes m=x(13−2t), x(t−1), −x, and d=1 exposed direct pin. Work on the restricted rectangle t∈[0,1], x∈[33/100,43/100]. Weighted mean slope is exactly zero, so K₁=0. K_n means the normalized coefficient from [the exact coefficient criterion](ODD_ANTIPODAL_LEADING_LOG_MOMENT_CRITERION.md). The directed certificate below proves each t has a unique simple K₃ zero in the x interval, and K₅<0 at that zero. It makes no claim for t>1, x outside this rectangle, or another grouping.

## Coefficient evaluator and exact verification

For group g let m_g be its slope, u_g=√(1+m_g²), α_g its shape. The generating series for Dirichlet moments is ∏_g (1−z(u_g+w m_g))^(-α_g). Its coefficient [z^n w^j] times n!/[(7)_n binom(n,j)] is E[U^(n−j)V^j], by the Dirichlet multinomial formula. Only degrees through five are needed. Feed these mixed moments to the finite K₃ and K₅ sums already derived, using E[v^r(1−v)^a]/E[v^(r+a)] = (1/2)_a/(7/2+r)_a for the normalized beta weight. Dual intervals propagate the x derivative using x′=1, t′=0.

The checker below uses entirely outward interval arithmetic on the fixed dyadic grid 2^−72. Integer floor/ceil handle negative rational conversion and products; sqrt uses floor integer sqrt with an outward unit increment on the upper end. Closed dyadic box partitions overlap safely. The coefficient recurrence is just finite convolution of the group series; optional diagnostic decimal printing is not used in any decision. Boundary cells certify K₃(x_L)>1/1000 and K₃(x_R)<−1/1000. On every leaf, dual intervals certify K₃_x<−1/10. Each leaf either excludes K₃=0 directly or certifies K₅<−1/100000. This proves no simultaneous K₃=K₅ zero in the rectangle and no earlier pole-free log tune in this family. The implicit-function theorem applies along the resulting unique K₃ branch.

Exact receipt: boundary slices 128; initial boxes 2048; visits 3400; sub-divided boxes 338; max refinement depth 1; leaves excluding K₃ 1388; leaves testing K₅ negativity 1674; failed 0. All four exact margin comparisons are true. The earlier floating scouting did not enter this proof.

For actual distinct pins fix t∈[1/128,1]. The three group slopes are separated by at least (33/100)/128. Retain the single first path; split the two middle subdivided paths symmetrically by ±η; split the eight subdivided paths of the last group by ±jη, j=1,…,4, retaining the last-group direct pin at its center. All shapes and symmetry preserve K₁=0. For sufficiently small fixed rational η>0 the pins are distinct across the whole compact t interval, and K₃ boundary signs and strict x derivative survive uniform continuity. The K₅ sign on the K₃ zeros likewise survives: a contrary sequence η→0 would have a convergent parameter subsequence in the compact rectangle, whose limit contradicted the certified grouped sign. Therefore these actual physical distinct tunes retain a simple pole (the nonzero K₅ term) rather than a leading logarithm. Restoring the ℓ and direct chord factors cannot remove the pole. No explicit δ for this last split, global root classification, or Picard–Fuchs rank is asserted.

## Standalone Node.js certificate

Run the following as `node checker.cjs`. An independent cold replay reproduced all counts and exact margins.

```js

const S=1n<<72n;
function fd(a,b){if(b<=0n)throw 0;let q=a/b,r=a%b;return r<0n?q-1n:q} function cd(a,b){return -fd(-a,b);}
function rat(a,b=1){a=BigInt(a); b=BigInt(b);return [fd(a*S,b),cd(a*S,b)]}
const Z=rat(0),O=rat(1);function add(a,b){return [a[0]+b[0],a[1]+b[1]]} function neg(a){return [-a[1],-a[0]]}function sub(a,b){return add(a,neg(b))}
function mul(a,b){let c=[a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1]].sort((x,y)=>x<y?-1:x>y?1:0);return [fd(c[0],S),cd(c[3],S)];}
function pinv(a){if(a[0]<=0n)throw 0;return [fd(S*S,a[1]),cd(S*S,a[0])];}
function isqrt(n){if(n<0n)throw 0; if(n<2n)return n;let l=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){let m=(l+n/l)/2n;if(m>=l)return l;l=m;}}
function sqrt(a){return [isqrt(a[0]*S),isqrt(a[1]*S)+1n];}
function A(v,d=Z){return [v,d]} const ZERO=A(Z),ONE=A(O);
function da(a,b){return A(add(a[0],b[0]),add(a[1],b[1]));}
function dm(a,b){return A(mul(a[0],b[0]),add(mul(a[0],b[1]),mul(a[1],b[0])));}
function ds(a,b){return A(mul(a[0],b),mul(a[1],b))}
function droot(a){let u=sqrt(a[0]);return A(u,mul(a[1],pinv(mul(rat(2),u))));}
function rise(a,n){let r=O;for(let i=0;i<n;i++)r=mul(r,add(a,rat(i)));return r;}
function halfR(m,n){let b=1n;for(let i=0;i<n;i++)b*=BigInt(m+2*i);return [b,2n**BigInt(n)];}
function intR(m,n){let b=1n;for(let i=0;i<n;i++)b*=BigInt(m+i);return b;}
function fact(n){return intR(1,n)}
function bin(n,k){let a=1n;for(let j=0;j<k;j++)a*=BigInt(n-j);return a/fact(k);}
function coeffs(n){let p=[];for(let h=0;h<=n;h++)for(let a=0;2*a<=h;a++){let h2=Math.floor(h/2),[p1,q1]=halfR(1,h2),[p2,q2]=halfR(1,a),[p3,q3]=halfR(7+n-2*a,a);let sign=(n%2?-1n:1n); // signs (n-h)+(h-2a)=n
let top=sign*bin(-h,n-h)*bin(h,2*a)*p1*p2*q3;
let bottom=q1*fact(h2)*q2*p3;
p.push([n-h,h-2*a,rat(top,bottom)]);}return p;}
const co3=coeffs(3),co5=coeffs(5);
const groups=[1,2,11].map(m=>Array.from({length:6},(_,n)=>{let [a,b]=halfR(m,n);return Array.from({length:n+1},(_,k)=>rat(a*bin(n,k),b*fact(n)));}));
const conv=Array.from({length:6},(_,n)=>Array.from({length:n+1},(_,s)=>rat(fact(n),intR(7,n)*bin(n,s))));
function data(T,X,N){
 let weights=[sub(rat(13),mul(rat(2),T)),sub(T,O),rat(-1)];
 let x=A(X,O);
 let p=Array.from({length:N+1},(_,i)=>Array(i+1).fill(ZERO));p[0][0]=ONE;
 for(let g=0;g<3;g++){
  let m=ds(x,weights[g]);let u=droot(da(ONE,dm(m,m)));
  let Up=[ONE],Mp=[ONE];for(let i=1;i<=N;i++){Up.push(dm(Up[i-1],u));Mp.push(dm(Mp[i-1],m));}
  let q=Array.from({length:N+1},(_,i)=>Array(i+1).fill(ZERO));
  for(let i=0;i<=N;i++)for(let j=0;j<=i;j++)for(let n=0;n<=N-i;n++)for(let k=0;k<=n;k++)
  q[i+n][j+k]=da(q[i+n][j+k],dm(p[i][j],ds(dm(Up[n-k],Mp[k]),groups[g][n][k])));
  p=q;
 }
 let kn=co=>co.reduce((s,[r,m,c])=>da(s,ds(p[r+m][m],mul(c,conv[r+m][m]))),ZERO);
 return [kn(co3),N>=5?kn(co5):ZERO];
}
function show(X){return X.map(x=>Number(x)/Number(S))}

function sl(X,n,j){let d=X[1]-X[0];return [X[0]+fd(BigInt(j)*d,BigInt(n)),X[0]+cd(BigInt(j+1)*d,BigInt(n))];}
let T0=[0n,S],X0=[rat(33,100)[0],rat(43,100)[1]];
let visits=0,cleared=0,rootBoxes=0,splits=0,maxDepth=0,failed=[],marginL=100n*S,marginR=-100n*S,Uder=-100n*S,Uk5=-100n*S;
const min=(a,b)=>a<b?a:b,max=(a,b)=>a>b?a:b;
for(let i=0;i<128;i++){
 let T=sl(T0,128,i),L=data(T,rat(33,100),3)[0][0],R=data(T,rat(43,100),3)[0][0];
 marginL=min(marginL,L[0]);marginR=max(marginR,R[1]);
 if(L[0]<=0n||R[1]>=0n)failed.push(["end",i,show(L),show(R)]);
}
function cert(T,X,d){
 if(++visits>6000)throw "cap";
 maxDepth=Math.max(maxDepth,d);let K=data(T,X,5);
 if(K[0][1][1]>=0n){if(d===3){failed.push(["der",show(T),show(X),show(K[0][1])]);return;}splits++;for(let i=0;i<2;i++)for(let j=0;j<2;j++)cert(sl(T,2,i),sl(X,2,j),d+1);return;}
 Uder=max(Uder,K[0][1][1]);
 if(K[0][0][0]>0n||K[0][0][1]<0n){cleared++;return;}
 if(K[1][0][1]<0n){rootBoxes++;Uk5=max(Uk5,K[1][0][1]);return;}
 if(d===3){failed.push(["k5",show(T),show(X),show(K[1][0])]);return;}
 splits++;for(let i=0;i<2;i++)for(let j=0;j<2;j++)cert(sl(T,2,i),sl(X,2,j),d+1);
}
for(let i=0;i<128;i++)for(let j=0;j<16;j++)cert(sl(T0,128,i),sl(X0,16,j),0);
let P={visits,cleared,rootBoxes,splits,maxDepth,failed,exact:[
 marginL>rat(1,1000)[1],marginR<rat(-1,1000)[0],Uder<rat(-1,10)[0],Uk5<rat(-1,100000)[0]
]};
P.bounds=[marginL,marginR,Uder,Uk5].map(x=>Number(x)/Number(S));console.log(JSON.stringify(P));
if (P.failed.length || !P.exact.every(Boolean) || P.visits!==3400 || P.cleared!==1388 || P.rootBoxes!==1674 || P.splits!==338 || P.maxDepth!==1) throw Error('exact cover mismatch');
```
