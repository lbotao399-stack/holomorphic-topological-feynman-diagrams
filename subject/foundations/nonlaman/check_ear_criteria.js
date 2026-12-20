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

const num=p=>new Map(p===0?[]:[[0,p]]);
const xvar=j=>new Map([[8**j,1]]);
function add(p,q,c=1){let r=new Map(p);for(let [d,v]of q){let w=(r.get(d)??0)+c*v;if(w)r.set(d,w);else r.delete(d);}return r;}
function mul(p,q){let r=new Map();for(let [i,a]of p)for(let [j,b]of q){let w=(r.get(i+j)??0)+a*b;if(w)r.set(i+j,w);else r.delete(i+j);}return r;}
function det(A){
 if(!A.length)return num(1);if(A.length===1)return A[0][0];
 return A[0].reduce((p,q,j)=>add(p,mul(q,det(A.slice(1).map(row=>row.filter((_,i)=>i!==j)))),(-1)**j),num(0));
}
const cut=(L,rows,cols)=>L.filter((_,i)=>!rows.includes(i)).map(row=>row.filter((_,i)=>!cols.includes(i)));
const Lof=(E,inn)=>{
 let L=inn.map(()=>inn.map(()=>num(0)));
 for(let [j,[a,b]] of E.entries()){
  let i=inn.indexOf(a),k=inn.indexOf(b), x=xvar(j);
  if(i>=0)L[i][i]=add(L[i][i],x);if(k>=0)L[k][k]=add(L[k][k],x);
  if(i>=0&&k>=0){L[i][k]=add(L[i][k],x,-1);L[k][i]=add(L[k][i],x,-1);}
 }
 return L;
};
const polys=(E,{x,z,ear})=>{
 let inn=ear.map(t=>t[1]),L=Lof(E,inn),D=det(L),F=det(Lof(E,[...inn,x]));
 let X=inn.map(a=>E.reduce((v,q,j)=>q.includes(a)&&q.includes(x)?add(v,xvar(j)):v,num(0)));
 let G=inn.map((_,i)=>inn.map((_,j)=>add(num(0),det(cut(L,[j],[i])),(-1)**(i+j))));
 let M=ear.map(([a,v,b])=>{
  let p=inn.map(j=>+(a===j)- +(b===j)),q=inn.map(j=>+(v===j)- +(b===j));
  let P=+(a===x)- +(b===x),Q=+(v===x)- +(b===x);
  let W=inn.map((_,i)=>inn.reduce((r,_,j)=>add(r,G[j][i],P*q[j]-Q*p[j]),num(0)));
  let H=[];
  for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
   let w=num(0);
   for(let k=0;k<4;k++)for(let l=k+1;l<4;l++){
    let weight=p[k]*q[l]-p[l]*q[k]; if(!weight)continue;
    w=add(w,det(cut(L,[i,j],[k,l])),weight*(-1)**(i+j+k+l));
   }
   H.push(w); W[j]=add(W[j],mul(w,X[i]));W[i]=add(W[i],mul(w,X[j]),-1);
  }
  return [W,H].map(arr=>[...new Set(arr.flatMap(p=>[...p.keys()]))]);
 });
 return {D:[...D.keys()],F:[...F.keys()],M,Dcoef:[...D.values()],Fcoef:[...F.values()]};
};
const val=(p,J)=>{
 let out=Infinity;
 for(let k of p){
  let v=0;for(let j=0;j<8;j++)if(J>>j&1)v+=(k>>(3*j))&7;
  if(v<out)out=v;
 }
 return out;
};
let checked=0,fail=0,counts={},criteria=[];
for(let rec of cases.filter(x=>x.ear)){
 let {D,F,M,Dcoef,Fcoef}=polys(rec.E,rec);
 if(Dcoef.some(x=>x!==1)||Fcoef.some(x=>x!==1))throw Error("bad graphic tree poly");
 const score=[];
 for(let arr=0;arr<16;arr++){
  let terms=M.map((a,i)=>a[arr>>i&1]);if(terms.some(x=>!x.length))continue;
  let q=pc(arr),min=Infinity;
  for(let J=1;J<255;J++){
   let m=2*pc(J)+terms.reduce((t,x)=>t+val(x,J),0)-(q+2)*val(D,J)-(4-q)*val(F,J);
   if(m<min)min=m;
  }
  score.push([arr,min]);
 }
 checked++;if(score.some(q=>q[1]<=0))fail++;
 let k=score.length?Math.min(...score.map(x=>x[1])):"local-zero";
 counts[k]=(counts[k]??0)+1;
 criteria.push({m:rec.m,x:rec.x,z:rec.z,score});
}
if(checked!==43||fail!==0||counts[1]!==43)throw Error("unexpected convergence census");
console.log(JSON.stringify({checked,fail,counts}));
