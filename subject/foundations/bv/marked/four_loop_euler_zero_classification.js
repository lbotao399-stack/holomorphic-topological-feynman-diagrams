const n=6, edge=[];for(let i=0;i<n;i++)for(let j=i+1;j<n;j++)edge.push([i,j]);
const idx=(i,j)=>edge.findIndex(([a,b])=>a===Math.min(i,j)&&b===Math.max(i,j));
function perms(x){return x.length===0?[[]]:x.flatMap((v,i)=>perms(x.slice(0,i).concat(x.slice(i+1))).map(p=>[v,...p]));}
const ps=perms([0,1,2,3,4,5]);
const maps=ps.map(p=>edge.map(([i,j])=>idx(p[i],p[j])));
function tr(p){let seen=new Set, a=[1,-1,0,0,0];for(let i=0;i<n;i++)if(!seen.has(i)){let j=i,k=0;do{seen.add(j);j=p[j];k++;}while(j!==i);for(let u=k;u<=4;u++)a[u]+=a[u-k];}return a[4];}
const ts=ps.map(tr);
function signature(a){let k=0;for(let i=0;i<a.length;i++)for(let j=i+1;j<a.length;j++)if(a[i]>a[j])k++;return (-1)**k;}
const seen=new Set, zero=[], hist={}, rows=[];let classes=0;
for(let mask=0;mask<32768;mask++){ if(seen.has(mask))continue;
 let es=[];for(let i=0;i<15;i++)if(mask&(1<<i))es.push(i);if(es.length!==9)continue;
 let reached=new Set([0]);for(let k=0;k<6;k++)for(let i of es){let [a,b]=edge[i];if(reached.has(a)||reached.has(b)){reached.add(a);reached.add(b);}}if(reached.size<6)continue;
 let sum=0, aut=0;
 for(let k=0;k<ps.length;k++){let im=es.map(i=>maps[k][i]),m=im.reduce((z,i)=>z|(1<<i),0);seen.add(m);if(m===mask){aut++;sum+=signature(im)*ts[k];}}
 if(sum%aut) throw Error("noninteger character multiplicity");
 classes++; const dim=sum/aut;hist[dim]=(hist[dim]||0)+1;
 const Es=es.map(i=>edge[i]);let bad=[],cuts=[];
 for(let s=1;s<63;s++){let v=[0,1,2,3,4,5].filter(i=>s&(1<<i));if(v.length<2)continue;
 let ee=Es.filter(([a,b])=>v.includes(a)&&v.includes(b));
 let reach=new Set([v[0]]);for(let k=0;k<6;k++)for(let [a,b]of ee)if(reach.has(a)||reach.has(b)){reach.add(a);reach.add(b);}
 if(reach.size===v.length&&ee.length>=2*(v.length-1))bad.push(v.join(""));
 if(v.length===5&&reach.size<5)cuts.push([0,1,2,3,4,5].find(i=>!v.includes(i)));
 }
 rows.push({E:Es.map(e=>e.join("")).join(","),deg:[0,1,2,3,4,5].map(i=>Es.filter(e=>e.includes(i)).length).sort(),aut,dim,bad,cuts});
 if(sum===0)zero.push({edges:es.map(i=>edge[i]),aut});
}
if(classes!==20||zero.length!==1) throw Error(JSON.stringify({classes,zero}));
console.log(rows);