
function flowCut(n, arcs, S, T) {
 const G=Array.from({length:n},()=>[]),original=[];
 function arc(u,v,c){const i=G[u].length,j=G[v].length,e={v,c,r:j};G[u].push(e);G[v].push({v:u,c:0n,r:i});original.push([u,v,c,e]);}
 for(const [u,v,c]of arcs)if(c>0n)arc(u,v,c);
 let value=0n,maxSend=arcs.reduce((a,e)=>a+e[2],0n);
 for(;;){
  const l=Array(n).fill(-1),Q=[S];l[S]=0;
  for(let i=0;i<Q.length;i++)for(const e of G[Q[i]])if(e.c>0n&&l[e.v]<0){l[e.v]=l[Q[i]]+1;Q.push(e.v);}
  if(l[T]<0){
   const R=l.map(x=>x>=0),balance=Array(n).fill(0n);
   let cut=0n;
   for(const [u,v,c,e] of original){
    const f=c-e.c;if(f<0n||f>c)throw Error("flow violates capacity");
    balance[u]-=f;balance[v]+=f;if(R[u]&&!R[v])cut+=c;
   }
   if(cut!==value||balance.some((x,i)=>x!==(i===S?-value:i===T?value:0n)))throw Error("bad max-flow/mincut certificate");
   return {value,reachable:R};
  }
  const next=Array(n).fill(0);
  function send(u,b){
   if(u===T)return b;
   for(;next[u]<G[u].length;next[u]++){
    const e=G[u][next[u]];
    if(e.c<=0n||l[e.v]!==l[u]+1)continue;
    const f=send(e.v,b<e.c?b:e.c);
    if(f>0n){e.c-=f;G[e.v][e.r].c+=f;return f;}
   }
   return 0n;
  }
  for(;;){let f=send(S,maxSend);if(!f)break;value+=f;}
 }
}
function scalarTest(n,D,edges,x,r) {
 D=BigInt(D); let count=BigInt(edges.length);
 if(x===r||n<3||D<2n||edges.some(([i,j])=>i===j))return {status:"input-or-zero"};
 let key=new Set();
 for(let [u,v]of edges){if(u>v)[u,v]=[v,u];const k=u+":"+v;if(key.has(k))return{status:"repeated-bare-edge",witness:[u,v]};key.add(k);}
 const [p,q]=x<r?[x,r]:[r,x];
 if(key.has(p+":"+q))return{status:"terminal-edge",witness:[p,q]};
 if((D-1n)*count!==D*BigInt(n-2))return{status:"not-scalar-count"};
 const aug=[...edges,[x,r]], C=Array(n).fill(0n), wt=D-1n;
 for(const [u,v]of aug){C[u]+=wt;C[v]+=wt;}
 const S=n,T=n+1,arcs=[];
 for(const [u,v]of aug)arcs.push([u,v,wt],[v,u,wt]);
 let base=0n;
 for(let i=0;i<n;i++){let d=C[i]-2n*D;if(d>=0){base+=d;arcs.push([S,i,d]);}else arcs.push([i,T,-d]);}
 const inf=1n+arcs.reduce((s,x)=>s+x[2],0n);
 let tests=0;
 for(const [u,v]of aug){
  const cut=flowCut(n+2,[...arcs,[S,u,inf],[S,v,inf]],S,T);tests++;
  const phi2=base-cut.value;
  if(phi2>-2n*(D+1n)){
   const W=Array.from({length:n},(_,i)=>i).filter(i=>cut.reachable[i]);
   const s=new Set(W),actual2=2n*(wt*BigInt(aug.filter(([a,b])=>s.has(a)&&s.has(b)).length)-D*BigInt(W.length));
   if(actual2!==phi2)throw Error("invalid mincut witness");
   return{status:"sparsity-obstruction",vertices:W,excess:(phi2/2n+D+1n).toString(),tests};
  }
 }
 return{status:"angular-generic",tests};
}
function brute(n,D,edges,x,r){
 if(edges.some(e=>e.includes(x)&&e.includes(r)))return "terminal-edge";
 const aug=[...edges,[x,r]];
 for(let k=1;k<1<<n;k++){
  let v=0;for(let s=k;s;s&=s-1)v++;
  if(v<2)continue;
  const e=aug.filter(([a,b])=>(k>>a&1)&&(k>>b&1)).length;
  if((D-1)*e>D*v-(D+1))return"sparsity-obstruction";
 }
 return"angular-generic";
}
let rng=9871n;
const rnd=m=>{rng=(48271n*rng)%2147483647n;return Number(rng%BigInt(m));};
let tally={};
for(let D=2;D<=8;D++)for(let k=1;k<=3;k++){
 const n=2+(D-1)*k,e=D*k;if(n>15)continue;
 const pairs=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)pairs.push([u,v]);
 for(let t=0;t<40;t++){
  const P=pairs.slice();
  for(let i=P.length-1;i>0;i--){let j=rnd(i+1);[P[i],P[j]]=[P[j],P[i]];}
  const E=P.slice(0,e),a=rnd(n),b=(a+1+rnd(n-1))%n;
  const g=scalarTest(n,D,E,a,b),ref=brute(n,D,E,a,b);
  if(g.status!==ref)throw Error("exhaustive count mismatch");
  tally[ref]=(tally[ref]??0)+1;
 }
}
function joinedPaths(D,k) {
 let E=[], n=2;
 for(let j=0;j<k;j++){
  let a=0,b=1;
  if(j>0){a=rnd(n);b=(a+1+rnd(n-1))%n;}
  let u=a;for(let l=1;l<D;l++){E.push([u,n]);u=n++;}
  E.push([u,b]);
 }
 return {E,n};
}
let fresh=[];
for(const [D,k]of [[3,40],[5,25],[11,12]]){
 const {E,n}=joinedPaths(D,k);
 let good=scalarTest(n,D,E,0,1);
 const bad=E.slice();bad[1]=[2,1];
 let negative=scalarTest(n,D,bad,0,1);
 if(good.status!=="angular-generic"||negative.status!=="sparsity-obstruction")throw Error("path benchmark mismatch");
 fresh.push({D,n,edges:E.length,good,negative});
}
const repeat=scalarTest(4,3,[[0,2],[0,2],[2,1]],0,1);
if(repeat.status!=="repeated-bare-edge")throw Error("bare multiedge guard");
console.log(JSON.stringify({tally,fresh}));

