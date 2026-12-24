// Exact rational replay, including native old time-slot normalization check.
function gcd(a,b){a=a<0n?-a:a;b=b<0n?-b:b;while(b)[a,b]=[b,a%b];return a||1n}
const f=(a,b=1n)=>{a=BigInt(a);b=BigInt(b);const d=gcd(a,b)*(b<0n?-1n:1n);return [a/d,b/d]};
const add=(a,b)=>f(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>f(a[0]*b[0],a[1]*b[1]),div=(a,b)=>f(a[0]*b[1],a[1]*b[0]),eq=(a,b)=>a[0]===b[0]&&a[1]===b[1];
const zero=f(0),one=f(1),pow=(x,n)=>Array.from({length:n}).reduce(y=>mul(y,x),one), prod=L=>L.reduce(mul,one);
function det(M){M=M.map(r=>r.slice());let d=one;for(let i=0;i<M.length;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);if(j<0)return zero;if(i!==j){[M[i],M[j]]=[M[j],M[i]];d=neg(d);}const x=M[i][i];d=mul(d,x);for(let k=i+1;k<M.length;k++){const t=div(M[k][i],x);for(let l=i+1;l<M.length;l++)M[k][l]=sub(M[k][l],mul(t,M[i][l]));}}return d;}
function inv(M){const n=M.length;M=M.map((r,i)=>[...r,...Array.from({length:n},(_,j)=>i===j?one:zero)]);for(let i=0;i<n;i++){const j=M.findIndex((r,k)=>k>=i&&r[i][0]);if(j<0)throw Error("singular");[M[i],M[j]]=[M[j],M[i]];let t=M[i][i];M[i]=M[i].map(a=>div(a,t));for(let k=0;k<n;k++)if(k!==i){t=M[k][i];M[k]=M[k].map((a,j)=>sub(a,mul(t,M[i][j])));}}return M.map(r=>r.slice(n));}

const E=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3]],Cy=[[1,-1,0,1,0,0],[1,0,-1,0,1,0],[0,1,-1,0,0,1]];
function matrix(g,x,S){
 const L=Array.from({length:4},()=>Array(4).fill(zero));
 E.forEach(([i,j],k)=>{L[i][i]=add(L[i][i],g[k]);L[j][j]=add(L[j][j],g[k]);L[i][j]=sub(L[i][j],g[k]);L[j][i]=L[i][j];});
 const V=[zero,...inv(L.slice(1).map(r=>r.slice(1))).map(r=>r[0])],I=E.map(([i,j],k)=>mul(g[k],sub(V[j],V[i])));
 let res=E.map(([i,j],k)=>{
  const z=Array(9).fill(zero);z[i]=f(-S[k]);z[j]=one;if(k<5)z[4+k]=mul(g[k],f(S[k]*x[i]-x[j],2));return z;});
 return [...res,...Cy.map(c=>[zero,zero,zero,zero,...c.slice(0,5).map((v,k)=>mul(f(v),I[k]))])];
}
const S0=[1,1,1,1,1,1];
for(const [g,x] of [[[1,2,3,4,5,1],[2,0,1,-3]],[[3,1,2,5,2,1],[-3,0,5,2]],[[2,5,1,3,4,1],[7,0,-1,-2]]]){
 let out=zero,base=matrix(g.map(t=>f(t)),x,S0);
 for(const u of [-1,1])for(const v of [-1,1]){let S=S0.slice();S[3]=u;S[4]=v;const M=matrix(g.map(t=>f(t)),x,S);
  for(let i=0;i<9;i++)for(let j=0;j<9;j++)if(j!==1&&!eq(M[i][j],base[i][j]))throw Error("not confined to one column");
  out=add(out,mul(f(u*v),det(M)));}
 if(out[0])throw Error("affine determinant cancellation");
}
function tree(mask){const q=[0,1,2,3],root=x=>{while(q[x]!==x)x=q[x];return x;};let n=0;for(let j=0;j<6;j++)if((mask>>j)&1){const [a,b]=E[j],x=root(a),y=root(b);if(x===y)return false;q[x]=y;n++;}return n===3;}
for(const deleted of [false,true]){
 const powers=[];for(let z=0;z<64;z++)if(!(deleted&&(z&1))&&tree(z))powers.push([1,3,5].reduce((x,j)=>x+((z>>j)&1),0));
 if(Math.min(...powers)!==1)throw Error("native2 weak tree degree");
}
const moment=div(f(8,189),mul(f(2),mul(f(16,5),f(256,315))));
if(!eq(moment,f(25,3072)))throw Error("exact pin moment ratio");
console.log(JSON.stringify({pin:"zero by one-column affine alternation",nativeMomentPiCoefficient:moment.map(String),mixedLossOrder:"w",uncut:true}));