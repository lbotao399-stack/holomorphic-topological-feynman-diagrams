const pc=Array(1024).fill(0);for(let i=1;i<1024;i++)pc[i]=pc[i>>1]+(i&1);
let perms=(ar)=>ar.length?[...ar.keys()].flatMap(i=>perms(ar.slice(0,i).concat(ar.slice(i+1))).map(r=>[ar[i],...r])):[[]];
let pp=perms([0,1,2,3,4]), EE=[];for(let i=0;i<5;i++)for(let j=i+1;j<5;j++)EE.push([i,j]);
const mk=(E,n)=>{let g=Array(n).fill(0);for(let [i,j] of E){g[i]|=1<<j;g[j]|=1<<i}return g};
const ec=(g,S)=>{let e=0;for(let i=0;i<g.length;i++)if(S>>i&1)e+=pc[S&g[i]];return e/2};
const tri=g=>g.some((r,i)=>g.some((s,j)=>((r>>j)&1)&&(r&s)));
const sk=(g,p)=>EE.reduce((a,[i,j],k)=>a+(((g[p[i]]>>p[j])&1)<<k),0);
const rim=[[0,1],[1,2],[2,3],[3,4],[4,0]];
let degms=[0,...Array.from({length:5},(_,i)=>1<<i),...Array.from({length:5},(_,i)=>(1<<i)|(1<<((i+2)%5)))];
let ext=[];for(let b=0;b<1024;b++){
 let m=pc[b];if(m<3||m>6)continue;
 let E=EE.filter((e,i)=>(b>>i)&1),g=mk(E,5);if(Math.min(...g.map(r=>pc[r]))<1||tri(g)||pp.some(p=>sk(g,p)<b))continue;
 ext.push([b,E,g]);}
let C5s=[];for(let i=0;i<1024;i++)if(pc[i]===5)C5s.push(i);
const seq=(g,S)=>{
 let p=[Math.log2(S&(-S))], used=1<<p[0];
 let v=pc[g[p[0]]&S]===2?g[p[0]]&S:0;
 if(!v)return null;
 for(let i=1;i<5;i++){
  let w=(g[p[i-1]]&S)&~used;
  if(!w)return null;
  let u=Math.log2(w&(-w));p.push(u);used|=1<<u;
 }
 return p;
};
const ckey=g=>{
 let best=null;
 for(let S of C5s){
  if(ec(g,S)!==5)continue;
  if(g.some((r,i)=>(S>>i&1)&&pc[r&S]!==2))continue;
  let r=seq(g,S);
  if(!r)throw Error("C5");
  let ext=Array.from({length:10},(_,i)=>i).filter(i=>!(S>>i&1));
  for(let flip of [0,1])for(let k=0;k<5;k++){
   let rim=Array.from({length:5},(_,i)=>r[(k+(flip?5-i:i))%5]);
   let key=ext.map(i=>rim.reduce((a,j,k)=>a+(((g[i]>>j)&1)<<k),0));
   let groups=[...new Set(key)].sort((a,b)=>a-b);
   let buckets=groups.map(a=>ext.filter((i,j)=>key[j]===a));
   let labels=[[]];
   for(let b of buckets)labels=labels.flatMap(p=>perms(b).map(q=>p.concat(q)));
   let prefix=key.slice().sort((a,b)=>a-b).map(x=>String.fromCharCode(65+x)).join("");
   for(let p of labels){
    let ss=prefix+String(sk(g,p)).padStart(4,"0");
    if(best===null||ss<best)best=ss;
   }
  }
 }
 return best;
};
let reps=new Map(),counts=[0,0,0], by=[];
for(let [b,E,ex] of ext){
 let picked=[], local=[0,0,0];
 const recurse=(i,sum,covered)=>{
  if(i===5){
   if(sum+E.length!==12||covered!==31)return;
   counts[0]++;local[0]++;
   let cross=[];for(let j=0;j<5;j++)for(let k=0;k<5;k++)if((picked[j]>>k)&1)cross.push([k,5+j]);
   let edges=rim.concat(E.map(([i,j])=>[i+5,j+5]),cross).map(([i,j])=>i<j?[i,j]:[j,i]).sort((a,b)=>10*(a[0]-b[0])+a[1]-b[1]);
   let g=mk(edges,10);
   for(let S=0;S<1023;S++)if(pc[S]>=6&&ec(g,S)>2*pc[S]-4)return;
   counts[1]++;local[1]++;
   let key=ckey(g);if(key===null)throw Error("no key");
   if(!reps.has(key)){reps.set(key,edges);counts[2]++;local[2]++}
   return;
  }
  for(let m of degms){
   let d=pc[m];if(d+pc[ex[i]]<3||sum+d+E.length>12||sum+d+2*(4-i)+E.length<12)continue;
   if(picked.some((p,j)=>(ex[i]>>j&1)&&(p&m)))continue;
   picked.push(m);recurse(i+1,sum+d,covered|m);picked.pop();
  }
 };
 recurse(0,0,0);
 by.push([b,E.length,local]);
}
if(JSON.stringify(counts)!==JSON.stringify([6610,6410,35]))throw Error("nonbipartite census mismatch");
console.error(JSON.stringify({outside:ext.length,counts,by}));
console.log(JSON.stringify([...reps.values()]));
