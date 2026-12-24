const bits=i=>1<<i, pc=a=>a.toString(2).replaceAll("0","").length;
const pair=Array.from({length:6},(_,a)=>Array.from({length:6-a-1},(_,t)=>[a,a+t+1])).flat();
const idx=(a,b)=>a<b?a*(11-a)/2+b-a-1:b*(11-b)/2+a-b-1;
const pms=[];
const gen=x=>x.length===6?pms.push(x):Array.from({length:6},(_,i)=>i).filter(i=>!x.includes(i)).forEach(i=>gen([...x,i]));
gen([]);
const shifts=pms.map(p=>pair.map(([a,b])=>idx(p[a],p[b])));
const es=m=>pair.filter((_,j)=>m>>j&1);
const connected=E=>{let S=new Set([0]),todo=[0];while(todo.length){let x=todo.pop();for(let [a,b] of E){if(b===x)[a,b]=[b,a];if(a===x&&!S.has(b)){S.add(b);todo.push(b);}}}return S.size===6;};
const relabel=(m,s)=>{let a=0;for(let i=0;i<15;i++)if(m>>i&1)a|=bits(s[i]);return a;};
function ears(E,x,z){
 let remain=new Set([0,1,2,3,4,5]), e=[...E],out=[];
 for(let i=0;i<4;i++){
  const a=[...remain].find(j=>j!==x&&j!==z&&e.filter(p=>p.includes(j)).length===2);
  if(a===undefined)return null;
  const [u,v]=e.filter(p=>p.includes(a)).map(p=>p.find(t=>t!==a));
  out.push([u,a,v]);e=e.filter(p=>!p.includes(a));remain.delete(a);
 }
 return e.length===0?out.reverse():null;
}
const cases=[];
for(let m=0;m<32768;m++){
 if(pc(m)!==8)continue;
 const E=es(m);if(!connected(E)||shifts.some(s=>relabel(m,s)<m))continue;
 const aut=shifts.filter(s=>relabel(m,s)===m);
 for(let i=0;i<15;i++){
  if(aut.some(s=>s[i]<i))continue;
  const [x,z]=pair[i], eligible=!(m>>i&1)&&[0,1,2,3,4,5].every(j=>j===x||j===z||E.filter(p=>p.includes(j)).length!==1);
  const ear=eligible?ears(E,x,z):null;
  cases.push({m,E,x,z,eligible,ear});
 }
}
const tail=[...new Set(cases.map(x=>x.m))].length;
console.log(JSON.stringify({topologies:tail,orbits:cases.length,eligible:cases.filter(x=>x.eligible).length,ear:cases.filter(x=>x.ear).length}));

function determinant(A){
 let sign=1n, previous=1n; A=A.map(row=>row.slice());
 for(let j=0;j<A.length-1;j++){
  let p=j;while(p<A.length&&A[p][j]===0n)p++;
  if(p===A.length)return 0n;
  if(p!==j){[A[p],A[j]]=[A[j],A[p]];sign=-sign;}
  for(let k=j+1;k<A.length;k++)for(let l=j+1;l<A.length;l++){
   let b=A[j][j]*A[k][l]-A[k][j]*A[j][l];
   if(b%previous!==0n)throw Error("nonexact Bareiss division");
   A[k][l]=b/previous;
  }
  previous=A[j][j];
 }
 return sign*A[A.length-1][A.length-1];
}
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const det2=(a,b)=>a[0]*b[1]-a[1]*b[0];

function overfull(r){
 for(let J=1;J<64;J++){
  let vv=pc(J);if(vv<2)continue;
  let n=r.E.filter(([a,b])=>(J>>a&1)&&(J>>b&1)).length;
  let fixed=(J>>r.x&1)+(J>>r.z&1);
  if(n>2*vv-(fixed===2?4:3))return [J,n,vv,fixed];
 }
 return null;
}
let nz=0,z=0,extraZero=0,nonEars=[];
for(let r of cases){
 const w=overfull(r);
 if(w){z++;if(r.eligible)extraZero++;}else{nz++;if(!r.ear)nonEars.push(r);}
 let inn=[0,1,2,3,4,5].filter(t=>t!==r.x&&t!==r.z), nonzero=0;
 for(let k=1n;k<=32n;k++){
  let Z=Array.from({length:6},(_,i)=>[1n+(k*BigInt((i+4)**3)+7n*BigInt(i))%197n,1n+(k*BigInt((i+3)**4)+5n*BigInt(i))%283n]);
  Z[r.x]=[1n,0n]; Z[r.z]=[0n,0n];
  const M=r.E.map(([a,b])=>{
   let q=sub(Z[a],Z[b]),v=inn.map(t=>BigInt(+(a===t)- +(b===t)));
   return [...v.map(t=>t*q[1]),...v.map(t=>-t*q[0])];
  });
  if(determinant(M)!==0n)nonzero++;
 }
 if(w?nonzero!==0:nonzero===0)throw Error("rigidity census witness mismatch");
}
console.log(JSON.stringify({z,nz,extraZero,nonEars:nonEars.length}));
