// Exact rational replay, including native old time-slot normalization check.
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const d=gcd(a,b)*(b<0n?-1n:1n);return [a/d,b/d]};
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const zero=f(0),one=f(1),pow=(x,n)=>Array.from({length:n}).reduce(y=>mul(y,x),one), prod=L=>L.reduce(mul,one);
function det(M){M=M.map(r=>r.slice());let d=one;for(let i=0;i<M.length;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);if(j<0)return zero;if(i!==j){[M[i],M[j]]=[M[j],M[i]];d=neg(d);}const x=M[i][i];d=mul(d,x);for(let k=i+1;k<M.length;k++){const t=div(M[k][i],x);for(let l=i+1;l<M.length;l++)M[k][l]=sub(M[k][l],mul(t,M[i][l]));}}return d;}
function inv(M){const n=M.length;M=M.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>i===j?one:zero)]);for(let i=0;i<n;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);if(j<0)throw Error("singular");[M[i],M[j]]=[M[j],M[i]];let t=M[i][i];M[i]=M[i].map(a=>div(a,t));for(let k=0;k<n;k++)if(k!==i){t=M[k][i];M[k]=M[k].map((a,j)=>sub(a,mul(t,M[i][j])));}}return M.map(r=>r.slice(n));}
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],Cy=[[1,-1,0,1,0,0],[1,0,-1,0,1,0],[0,1,-1,0,0,1]],g=[one,f(3,2),f(3,2),f(3,2),f(3,2),one],sg=[-1,1,1,1,1,1];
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
const [active,Q]=expect(1),[mixed]=expect(2);
if(!eq(active,f(-81,10000))||!eq(mixed,f(9,5000)))throw Error("Wick");
if(JSON.stringify(Q)!==JSON.stringify([[2,2,["-81","2000"]],[2,3,["81","1000"]],[3,3,["-81","2000"]]]))throw Error("active Wick polynomial");
const oldSq=div(prod([pow(f(15,2),2),pow(f(55,4),2),pow(f(3,2),12),pow(f(8,11),2)]),prod([f(4),cof(D),pow(cof(U),8)]));
const nativeSq=div(mul(pow(mul(f(4),mixed),2),prod(g)),prod([det(MB),pow(det(Gamma),2),pow(prod(g.slice(0,5)),2)]));
if(!eq(oldSq,nativeSq))throw Error("shared normalization factor four");
const L=mat(Array(6).fill(one),sg).map((r,i)=>r.map((v,j)=>sub(mul(f(16),v),i===j?one:zero)));
if(Array.from({length:4},(_,i)=>det(L.slice(0,i+1).map(r=>r.slice(0,i+1)))).some(x=>x[0]<=0n))throw Error("coercivity");
const massPower=4*64+35, configuredMass=300, cutoffPower=900;
if(massPower>configuredMass||cutoffPower/2<=configuredMass+104)throw Error("onset");
console.log(JSON.stringify({active:active.map(String),mixed:mixed.map(String),Q,massLower:"2^-300",cutoff:"2^-900"}));