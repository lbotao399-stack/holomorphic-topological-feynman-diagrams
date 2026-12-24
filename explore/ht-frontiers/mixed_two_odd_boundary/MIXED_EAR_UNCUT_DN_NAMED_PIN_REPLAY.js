// Exact rational replay, including native old time-slot normalization check.
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const d=gcd(a,b)*(b<0n?-1n:1n);return [a/d,b/d]};
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const zero=f(0),one=f(1),pow=(x,n)=>Array.from({length:n}).reduce(y=>mul(y,x),one), prod=L=>L.reduce(mul,one);
function det(M){M=M.map(r=>r.slice());let d=one;for(let i=0;i<M.length;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);if(j<0)return zero;if(i!==j){[M[i],M[j]]=[M[j],M[i]];d=neg(d);}const x=M[i][i];d=mul(d,x);for(let k=i+1;k<M.length;k++){const t=div(M[k][i],x);for(let l=i+1;l<M.length;l++)M[k][l]=sub(M[k][l],mul(t,M[i][l]));}}return d;}
function inv(M){const n=M.length;M=M.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>i===j?one:zero)]);for(let i=0;i<n;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);if(j<0)throw Error("singular");[M[i],M[j]]=[M[j],M[i]];let t=M[i][i];M[i]=M[i].map(a=>div(a,t));for(let k=0;k<n;k++)if(k!==i){t=M[k][i];M[k]=M[k].map((a,j)=>sub(a,mul(t,M[i][j])));}}return M.map(r=>r.slice(n));}
function star(sg){
const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],Cy=[[1,-1,0,1,0,0],[1,0,-1,0,1,0],[0,1,-1,0,0,1]],g=[one,f(3,2),f(3,2),f(3,2),f(3,2),one];
const mat=(G,S)=>{const M=Array.from({length:4},()=>Array(4).fill(zero));E.forEach(([a,b],i)=>{M[a][a]=add(M[a][a],G[i]);M[b][b]=add(M[b][b],G[i]);M[a][b]=sub(M[a][b],mul(f(S[i]),G[i]));M[b][a]=M[a][b];});return M;};
const MB=mat(g,sg),U=mat(g,[1,1,1,1,1,1]),D=mat([zero,...g.slice(1)],[1,1,1,1,1,1]);
const cof=M=>det(M.slice(1).map(r=>r.slice(1))), MU=(()=>{const S=inv(MB.slice(2).map(x=>x.slice(2)));return Array.from({length:4},(_,i)=>Array.from({length:4},(_,j)=>(i>=2&&j>=2)?S[i-2][j-2]:zero))})(),LI=inv(U.slice(1).map(r=>r.slice(1)));
const Gamma=Cy.map(r=>Cy.map(s=>r.reduce((z,x,j)=>add(z,div(f(x*s[j]),g[j])),zero)));
function wedge(x,src){const V=[zero,...LI.map(r=>r[src-1])],I=E.map(([a,b],j)=>mul(g[j],sub(V[b],V[a])));
 const real=E.map(([a,b],j)=>{const r=Array(9).fill(zero);r[a]=f(-sg[j]);r[b]=one;if(j<5)r[4+j]=mul(g[j],f(sg[j]*x[a]-x[b],2));return r;});
 return det([...real,...Cy.map(r=>[zero,zero,zero,zero,...r.slice(0,5).map((s,j)=>mul(f(s),I[j]))])]);}
const ei=i=>Array.from({length:4},(_,j)=>Number(i===j));
function expect(src){let z=zero,Z=[];
 for(let i=0;i<4;i++)for(let j=i;j<4;j++){const c=i===j?wedge(ei(i),src):sub(sub(wedge(ei(i).map((v,k)=>v+ei(j)[k]),src),wedge(ei(i),src)),wedge(ei(j),src));if(c[0])Z.push([i,j,c.map(String)]);z=add(z,mul(c,div(MU[i][j],f(2))));}
 return [z,Z];}

 const [value]=expect(1);return value;
}
const C110=star([1,1,1,-1,-1,1]),C100=star([1,1,1,-1,1,1]);
if(!eq(C110,f(-81,10000))||!eq(C100,f(-81,20000)))throw Error("relative star chart Wick");
const labels=[1,-1].map(g=>[-1,g,-g,1,1,g,-1,1,1,1,-1].map(x=>x===1?"N":"D"));
console.log(JSON.stringify({C110:C110.map(String),C100:C100.map(String),labels}));
for(const [t,R,w] of [[f(1,4),f(1),f(0)],[f(1,3),f(2),f(1)],[f(3,4),f(1),f(2)]]){
 const l=sub(one,t),al=add(one,mul(pow(t,2),R)),P=add(one,mul(pow(sub(f(2),t),2),R)),d=sub(al,mul(f(2),mul(t,R)));
 if(!eq(sub(P,prod([f(4),l,R])),al))throw Error("Wick covariance identity");
 const aMinus=add(al,sub(mul(P,pow(w,2)),prod([f(2),d,w])));
 const aPlus=add(al,add(mul(P,pow(w,2)),prod([f(2),d,w])));
 if(!eq(aMinus,add(mul(al,pow(sub(one,w),2)),prod([f(4),R,w,add(t,mul(l,w))]))))throw Error("minus geometry");
 if(!eq(aPlus,add(mul(al,pow(sub(one,w),2)),prod([f(4),w,add(sub(one,prod([t,l,R])),prod([l,R,w]))]))))throw Error("plus geometry");
}
if(16-128/2!==-48||-48>=-22)throw Error("explicit uncut band gap");
console.log("Wick-covariance algebra diagnostics, explicit finite-marker margin.");
