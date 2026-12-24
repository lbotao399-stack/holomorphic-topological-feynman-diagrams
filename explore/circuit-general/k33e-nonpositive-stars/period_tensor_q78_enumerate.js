function enumerate(q){
const G=[[0,1],[0,3],[1,3],[2,3],[0,4],[0,5],[1,4],[1,5],[2,4],[2,5]], maps=[];
for(const r of [[3,4,5],[3,5,4],[4,3,5],[4,5,3],[5,3,4],[5,4,3]])
 for(const [u,v] of [[0,1],[1,0]]){
  const p=[u,v,2,...r];
  maps.push(G.map(([x,y])=>G.findIndex(([z,w])=>(z===p[x]&&w===p[y])||(z===p[y]&&w===p[x]))))
 }
const cuts=[];
for(let mask=1;mask<63;mask++){
 const rank=mask.toString(2).split("1").length-2;
 const ids=G.map(([a,b],i)=>(((mask>>a)&1)&&((mask>>b)&1))?i:-1).filter(i=>i>=0);
 if(ids.length>rank)cuts.push([q*rank,ids]);
}
const d0=[0,1,4,5],d1=[0,2,6,7], a=Array(10).fill(0), D={}; let total=0, arms=0;
function add(i,k){
 if(i<10){
  for(let j=Math.max(1,k-(9-i)*(q-1));j<=Math.min(q-1,k-9+i);j++){
   a[i]=j;add(i+1,k-j)
  }
  return;
 }
 const m=2*q-a[0]-a[1]-a[4]-a[5],n=2*q-a[0]-a[2]-a[6]-a[7];
 if(m<0||n<0)return;
 for(const [r,ids] of cuts){
  let s=0;for(const j of ids)s+=q-a[j];if(s>=r)return;
 }
 total++;
 let bad=0;
 for(const [i,j] of [[1,2],[4,6],[5,7]])if(q-a[i]<m||q-a[j]<n)bad++;
 if(bad<2){arms++;return}
 let key=null;
 for(const p of maps){const x=p.map(i=>a[i]);if(key===null||x.some((t,j)=>x.slice(0,j).every((s,k)=>s===key[k])&&t<key[j]))key=x;}
 let label=key.join(",");
 D[label]=(D[label]||0)+1;
}
add(0,5*q);
return {total,arms,D};
}

const fs=require("node:fs");
const data=JSON.parse(fs.readFileSync(process.argv[2],"utf8").match(/^DATA = (.*)/m)[1]);
const assert=require("node:assert/strict");
for (const [q, expected] of data) {
 const actual=enumerate(q);
 assert.deepEqual(actual.D,expected);
 assert.deepEqual([actual.total,actual.arms,Object.keys(actual.D).length],({7:[186052,184318,150],8:[665554,655664,849]})[q]);
 console.log(q, actual.total, actual.arms, Object.keys(actual.D).length);
}
