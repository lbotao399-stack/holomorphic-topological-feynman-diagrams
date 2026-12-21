// Exact rational replay, including native old time-slot normalization check.
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const d=gcd(a,b)*(b<0n?-1n:1n);return [a/d,b/d]};
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const zero=f(0),one=f(1),pow=(x,n)=>Array.from({length:n}).reduce(y=>mul(y,x),one), prod=L=>L.reduce(mul,one);
function det(M){M=M.map(r=>r.slice());let d=one;for(let i=0;i<M.length;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);if(j<0)return zero;if(i!==j){[M[i],M[j]]=[M[j],M[i]];d=neg(d);}const x=M[i][i];d=mul(d,x);for(let k=i+1;k<M.length;k++){const t=div(M[k][i],x);for(let l=i+1;l<M.length;l++)M[k][l]=sub(M[k][l],mul(t,M[i][l]));}}return d;}
function inv(M){const n=M.length;M=M.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>i===j?one:zero)]);for(let i=0;i<n;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);if(j<0)throw Error("singular");[M[i],M[j]]=[M[j],M[i]];let t=M[i][i];M[i]=M[i].map(a=>div(a,t));for(let k=0;k<n;k++)if(k!==i){t=M[k][i];M[k]=M[k].map((a,j)=>sub(a,mul(t,M[i][j])));}}return M.map(r=>r.slice(n));}

function testPoint(a){
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],Cy=[[1,-1,0,1,0,0],[1,0,-1,0,1,0],[0,1,-1,0,0,1]],g=[a,f(3,2),f(3,2),f(3,2),f(3,2),one],sg=[-1,1,1,1,1,1];
const mat=(G,S)=>{const M=Array.from({length:4},()=>Array(4).fill(zero));E.forEach(([a,b],i)=>{M[a][a]=add(M[a][a],G[i]);M[b][b]=add(M[b][b],G[i]);M[a][b]=sub(M[a][b],mul(f(S[i]),G[i]));M[b][a]=M[a][b];});return M;};
const MB=mat(g,sg),U=mat(g,[1,1,1,1,1,1]),D=mat([zero,...g.slice(1)],[1,1,1,1,1,1]);
const cof=M=>det(M.slice(1).map(r=>r.slice(1))), MU=inv(MB),LI=inv(U.slice(1).map(r=>r.slice(1)));
const Gamma=Cy.map(r=>Cy.map(s=>r.reduce((z,x,j)=>add(z,div(f(x*s[j]),g[j])),zero)));
function wedge(x,src){const V=[zero,...LI.map(r=>r[src-1])],I=E.map(([a,b],j)=>mul(g[j],sub(V[b],V[a])));
 const real=E.map(([a,b],j)=>{const r=Array(9).fill(zero);r[a]=f(-sg[j]);r[b]=one;if(j<5)r[4+j]=mul(g[j],f(sg[j]*x[a]-x[b],2));return r;});
 return det([...real,...Cy.map(r=>[zero,zero,zero,zero,...r.slice(0,5).map((s,j)=>mul(f(s),I[j]))])]);}
const ei=i=>Array.from({length:4},(_,j)=>Number(i===j));
function expect(src){let z=zero,Z=[];
 for(let i=0;i<4;i++)for(let j=i;j<4;j++){const c=i===j?wedge(ei(i),src):sub(sub(wedge(ei(i).map((v,k)=>v+ei(j)[k]),src),wedge(ei(i),src)),wedge(ei(j),src));if(c[0])Z.push([i,j,c.map(String)]);z=add(z,mul(c,div(MU[i][j],f(2))));}
 return [z,Z];}

const [active]=expect(1),[mixed]=expect(2);
const C=f(3,2),P=f(15,2),K=add(f(39,4),mul(f(4),a)),m=div(mul(f(9,4),add(one,div(a,C))),K);
const activeExact=neg(div(prod([a,f(81,16),C]),prod([f(4),f(15),pow(add(a,C),3)])));
if(!eq(active,activeExact))throw Error("closed active Wick");
const oldSq=div(prod([pow(a,4),pow(P,2),pow(K,2),pow(f(3,2),12),pow(sub(one,m),2)]),prod([f(4),cof(D),pow(cof(U),8)]));
const nativeSq=div(mul(pow(mul(f(4),mixed),2),prod(g)),prod([det(MB),pow(det(Gamma),2),pow(prod(g.slice(0,5)),2)]));
if(!eq(oldSq,nativeSq))throw Error("gauge-corrected mixed normalization "+String(a));
return {a:a.map(String),active:active.map(String),mixed:mixed.map(String)};
}
const points=[f(1,2),f(1),f(2)].map(testPoint);
let minima=0;
for(let mask=0;mask<16;mask++){
 const [b,c,d,e]=Array.from({length:4},(_,j)=>1n+BigInt((mask>>j)&1));
 const Delta=(b+d+1n)*(c+e+1n)-1n;
 const tau=(b+c)*Delta-b*b*(c+e+1n)-2n*b*c-c*c*(b+d+1n);
 const L=(b*c*d*e)**3n*32n**5n,R=8n**3n*tau**5n;
 if(L<R)throw Error("deleted mass corner");
 if(L===R){if(b+c+d+e!==7n)throw Error("minimum assignment");minima++;}
}
if(minima!==4||3n*16n*2n**12n<=512n*4n*81n)throw Error("mass lower");
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]];
let minPivot=[];
for(const refl of [1,2,3,4]){
 let M=Array.from({length:4},()=>Array(4).fill(0));
 for(let j=1;j<6;j++){let [u,v]=E[j];M[u][u]+=2;M[v][v]+=2;M[u][v]+=j===refl?2:-2;M[v][u]=M[u][v];}
 for(let j=0;j<4;j++)M[j][j]--;
 const minors=Array.from({length:4},(_,j)=>det(M.slice(0,j+1).map(r=>r.slice(0,j+1).map(x=>f(x)))));
 if(minors.some(x=>x[0]<=0n))throw Error("M not >I/2");
 minPivot.push(minors.map(x=>String(x[0])));
}
const T=[ [2,0,-1],[0,2,-1],[-1,-1,3] ].map(r=>r.map(x=>f(x)));
if(!eq(det(T),f(8)))throw Error("K4 minus edge tree count");
if(65n**2n+48n>=9n*2n**9n||49n**5n>=10n*32n**5n||9n*2n**12n<=28160n)throw Error("active gate constants");
if(2**-12-2**-55<=2**-13||120/2-(24+30)<6)throw Error("gate comparison");
console.log(JSON.stringify({points,minima,boxMass:"2^-12",minPivot,activeExponent:-30,mixedExp:24,epsilon:"2^-120"}));