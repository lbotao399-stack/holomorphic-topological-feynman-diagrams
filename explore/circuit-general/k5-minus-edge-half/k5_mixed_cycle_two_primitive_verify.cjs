function verify(data){
const V=[0,1,2,3,4,5], E=[];for(let i=0;i<6;i++)for(let j=i+1;j<6;j++)E.push([i,j]);const x=(i,j)=>E.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
function assert(a){if(!a)throw Error("certificate failure");}
const decode=k=>[...k].map(c=>c.charCodeAt(0)-80), encode=z=>z.map(t=>String.fromCharCode(t+80)).join("");
function canon(z){let order=V.map(i=>V.filter(j=>i!==j).map(j=>z[x(i,j)]).sort((a,b)=>a-b).map(t=>String.fromCharCode(t+80)).join("")).sort(), key=null;function f(p){if(p.length===6){let k=encode(E.map(([i,j])=>z[x(p[i],p[j])]));if(key===null||k<key)key=k;return}for(const i of V)if(!p.includes(i)&&encode(V.filter(j=>i!==j).map(j=>z[x(i,j)]).sort((a,b)=>a-b))===order[p.length])f([...p,i]);}f([]);return key;}
const cut=[];for(let m=1;m<63;m++){let s=V.filter(i=>m>>i&1);if(s.length>=2&&s.length<=4)cut.push([E.map(([i,j],k)=>s.includes(i)&&s.includes(j)?k:-1).filter(i=>i>=0),5*(s.length-1)]);}
function strict(z){assert(V.every(i=>V.filter(j=>j!==i).reduce((a,j)=>a+z[x(i,j)],0)===10));assert(cut.every(([s,b])=>s.reduce((a,j)=>a+z[j],0)<b));}
function flatten(z,c){for(const j of V)if(j!==c)z[x(c,j)]=10-V.filter(i=>i!==j&&i!==c).reduce((a,i)=>a+z[x(i,j)],0);return z;}
function patch(map,k,v){let a=(map.get(k)??0n)+v;if(a)map.set(k,a);else map.delete(k);}
function positionRow(k,c,v,w){assert(new Set([c,v,w]).size===3);let z=decode(k);strict(z);let L=V.filter(i=>![c,v,w].includes(i)), m=new Map();patch(m,k,BigInt(10-2*z[x(v,w)]-L.reduce((a,j)=>a+z[x(v,j)],0)));for(const j of L)for(const u of [x(v,w),x(w,j)]){let g=x(v,j);if(!z[g])continue;let y=z.slice();y[g]+=2;y[u]-=2;flatten(y,c);strict(y);patch(m,canon(y),BigInt(z[g]*(u===x(v,w)?-1:1)));}return m;}
const known=new Set(data.known),unknown=data.order.filter(k=>!known.has(k)&&!k.startsWith("#"));
function cmp(a,b){return JSON.stringify(a)===JSON.stringify(b);}
for(const k of known){const e=data.chart[k],z=decode(k);strict(z);assert(e.m==="two"&&e.h===0&&z[x(e.i,e.j)]===0);const t=V.filter(i=>![e.c,e.i,e.j].includes(i));assert(new Set([e.c,e.i,e.j]).size===3&&cmp(t,e.T));const ss=[e.i,e.j].map(i=>t.map(j=>z[x(i,j)]));assert(cmp(ss,e.ss));assert(ss.every(s=>s.every(v=>v>=0)&&s.reduce((a,b)=>a+b,0)>5&&(s.includes(0)||s.every(v=>v%2===s[0]%2))));assert(cmp(t.flatMap(i=>t.filter(j=>j>i).map(j=>z[x(i,j)])),e.b));}
function gd(a,b){return b?gd(b,a%b):a<0n?-a:a;}function norm(a){let g=0n;for(const v of a.values())g=gd(g,v);if(g>1n)for(const [k,v] of a)a.set(k,v/g);return a;}
const piv=new Map();function reduction(a,save){for(const k of unknown){let t=a.get(k);if(!t)continue;let b=piv.get(k);if(!b){if(save){piv.set(k,norm(a));return null;}continue;}let d=b.get(k),g=gd(t,d);for(const [l,v] of a)a.set(l,v*(d/g));for(const [l,v] of b)patch(a,l,-(t/g)*v);norm(a);}return a;}
for(const r of data.rows)reduction(positionRow(...r),true);
for(let i=0;i<2;i++)assert(reduction(new Map([[data.seeds[i],1n],[i===0?"#P":"#Q",-1n]]),true)===null);
for(let i=2;i<4;i++){let q=reduction(new Map([[data.seeds[i],1n],["#T",-1n]]),false), r=new Map(data.T[i-2].map(([a,b])=>[a,BigInt(b)]));assert(q.size===r.size);let key=r.keys().next().value;assert([...q].every(([k,v])=>r.has(k)&&v*r.get(key)===r.get(k)*q.get(key)));assert([...q.keys()].every(k=>known.has(k)||k.startsWith("#")));}
return [data.rows.length,known.size,data.out.length,piv.size];
}
const fs=require('node:fs'); console.log(verify(JSON.parse(fs.readFileSync(process.argv[2],'utf8'))));

