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

function pebbleRank(n,D,E,x,r) {
 const out=Array.from({length:n},()=>new Set()),dir=[],p=Array(n).fill(D);
 let moves=0,searched=0,first=null,rejected=0;
 const needed=D+2, l=D+1;
 function more(u,v) {
  const from=Array(n).fill(-2),Q=[u,v];from[u]=from[v]=-1;
  let donor=-1;
  for(let a=0;a<Q.length&&donor<0;a++){
   for(const j of out[Q[a]]){
    const w=dir[j][1];
    if(from[w]!==-2)continue;
    from[w]=j;Q.push(w);
    if(p[w]>0){donor=w;break;}
   }
  }
  searched++;
  if(donor<0)return Q;
  for(let w=donor;from[w]>=0;){
   const j=from[w],z=dir[j][0];
   if(p[w]<=0||!out[z].delete(j))throw Error("invalid reversal");
   p[w]--;p[z]++;dir[j]=[w,z];out[w].add(j);w=z;moves++;
  }
  return null;
 }
 function insert(u,v) {
  while(p[u]+p[v]<needed){
   const R=more(u,v);
   if(R){
    const U=new Set(R),inside=dir.filter(([a,b])=>U.has(a)&&U.has(b)).length;
    if(inside!==D*R.length-l)throw Error("bad tight-block witness");
    if(!first)first={vertices:R.slice().sort((a,b)=>a-b),candidate:[u,v],
                     acceptedInside:inside};
    rejected++;return false;
   }
  }
  const a=(p[u]>0?u:v),b=(a===u?v:u);
  p[a]--;out[a].add(dir.length);dir.push([a,b]);return true;
 }
 for(let k=0;k<D-1;k++)if(!insert(x,r))throw Error("fake edge not independent");
 for(const [u,v] of E)for(let k=0;k<D-1;k++)insert(u,v);
 if(p.some((v,i)=>v+out[i].size!==D))throw Error("pebble conservation");
 return {genericPinnedRank:dir.length-(D-1),ambientPinnedColumns:D*(n-2),rejected,moves,searched,first};
}

let cross={positive:0,negative:0,terminal:0};
for(let D=2;D<=8;D++)for(let k=1;k<=3;k++){
 const n=2+(D-1)*k,e=D*k;if(n>15)continue;
 const pairs=[];for(let u=0;u<n;u++)for(let v=u+1;v<n;v++)pairs.push([u,v]);
 for(let t=0;t<40;t++){
  const P=pairs.slice();for(let i=P.length-1;i>0;i--){let j=rnd(i+1);[P[i],P[j]]=[P[j],P[i]];}
  const E=P.slice(0,e),a=rnd(n),b=(a+1+rnd(n-1))%n;
  const ref=brute(n,D,E,a,b);
  if(ref==="terminal-edge"){cross.terminal++;continue;}
  const rank=pebbleRank(n,D,E,a,b);
  if((rank.rejected===0)!==(ref==="angular-generic"))throw Error("pebble/exhaustive mismatch");
  if(rank.rejected===0)cross.positive++;else cross.negative++;
 }
}
let scale=[];
for(const [D,k]of [[3,500],[5,250],[11,100]]){
 const {E,n}=joinedPaths(D,k);
 const good=pebbleRank(n,D,E,0,1);
 const bad=E.slice();bad[1]=[2,1];
 const negative=pebbleRank(n,D,bad,0,1);
 if(good.genericPinnedRank!==D*(n-2)||negative.rejected!==D-2)throw Error("large clone benchmark mismatch");
 scale.push({D,n,edges:E.length,good,negative});
}
console.log(JSON.stringify({cross,scale}));
