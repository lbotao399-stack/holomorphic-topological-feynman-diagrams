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

function strong(r,J){
 let components=[],todo=new Set([0,1,2,3,4,5]);
 while(todo.size){
  let a=todo.values().next().value,comp=[a];todo.delete(a);
  for(let q=0;q<comp.length;q++){
   for(let [i,[a,b]] of r.E.entries())if(!(J>>i&1)){
    if(b===comp[q])[a,b]=[b,a];
    if(a===comp[q]&&todo.has(b)){todo.delete(b);comp.push(b);}
   }
  }
  components.push(comp);
 }
 return components;
}
let casesBorder=0,total=0,records=[];
for(let r of cases.filter(r=>!overfull(r))){
 let h=[];
 for(let J=1;J<255;J++){
  let S=strong(r,J),delta=+!S.some(a=>a.includes(r.x)&&a.includes(r.z)),d=S.filter(a=>!a.includes(r.x)&&!a.includes(r.z)).length,k=pc(J);
  if(delta===0&&k===2*d){
   if(d===0||S.filter(a=>!a.includes(r.x)).some(t=>t.length!==1))throw Error("not isolated");
   total++; h.push([J,d]);records.push({r,J,d,S});
  }
  if(delta===1&&k<=2*d||k<2*d)throw Error("margin below expected");
 }
 if(h.length)casesBorder++;
}
console.log(JSON.stringify({casesBorder,total,byd:records.reduce((s,r)=>(s[r.d]=(s[r.d]??0)+1,s),{})}));

const prime=65521;
const mod=x=>((x%prime)+prime)%prime;
const inv=[0,1];
for(let i=2;i<prime;i++)inv[i]=mod(-Math.floor(prime/i)*inv[prime%i]);
function dt(M){
 let A=M.map(r=>r.map(mod)),d=1;
 for(let j=0;j<A.length;j++){
  let k=j;while(k<A.length&&A[k][j]===0)k++;if(k===A.length)return 0;
  if(k!==j){[A[k],A[j]]=[A[j],A[k]];d=mod(-d);}
  d=mod(d*A[j][j]);const z=inv[A[j][j]];
  for(let i=j+1;i<A.length;i++){let r=mod(A[i][j]*z); for(let k=j+1;k<A.length;k++)A[i][k]=mod(A[i][k]-r*A[j][k]);}
 }
 return d;
}
function interpolate(y){
 const p=y.map(()=>0);let poly=[1],fact=1;
 for(let n=0;n<p.length;n++){
  let w=mod(y[0]*inv[fact]);
  for(let i=0;i<poly.length;i++)p[i]=mod(p[i]+w*poly[i]);
  poly=[...poly.map((v,i)=>mod((poly[i-1]??0)-n*v)),poly[poly.length-1]];
  fact=mod(fact*(n+1));y=y.slice(1).map((d,i)=>mod(d-y[i]));
 }
 return p;
}
const evalPoly=(c,x)=>c.reduceRight((a,b)=>mod(a*x+b),0);
const target=Array.from({length:33},(_,i)=>i*i);
if(JSON.stringify(interpolate(target.map((_,i)=>evalPoly(target,i))))!==JSON.stringify(target))throw Error("bad interp");

function mixedCoeffs(r,J,seed){
 let inn=[0,1,2,3,4,5].filter(v=>v!==r.x&&v!==r.z);
 let dat=r.E.map((_,i)=>1+((r.m+1)*(i+seed)**3+5*J)%47);
 let source=inn.map(a=>(a+seed+2)**3%37-18);
 let v=r.E.map(([a,b])=>inn.map(j=>+(j===a)- +(j===b)));
 let partitions=[];
 for(let k=0;k<256;k++)if(pc(k)===4){
  let A=Array.from({length:8},(_,i)=>i).filter(i=>k>>i&1),B=Array.from({length:8},(_,i)=>i).filter(i=>!(k>>i&1));
  let s=mod((-1)**A.reduce((t,i)=>t+i,0)*dt(A.map(i=>v[i]))*dt(B.map(i=>v[i])));
  if(s)partitions.push([A,B,s]);
 }
 const polys=Array.from({length:15},()=>[]);
 for(let tau=0;tau<33;tau++){
  let c=dat.map((a,i)=>J>>i&1?a*tau:a),L=inn.map(()=>inn.map(()=>0)),s=inn.map(()=>0);
  for(let [k,[a,b]] of r.E.entries()){
   let i=inn.indexOf(a),j=inn.indexOf(b),w=c[k];
   if(i>=0){L[i][i]+=w;if(b===r.x)s[i]+=w;}
   if(j>=0){L[j][j]+=w;if(a===r.x)s[j]+=w;}
   if(i>=0&&j>=0){L[i][j]-=w;L[j][i]-=w;}
  }
  let D=dt(L),G=inn.map((_,i)=>inn.map((_,j)=>mod((-1)**(i+j)*dt(L.filter((_,k)=>k!==j).map(row=>row.filter((_,k)=>k!==i))))));
  let p=G.map(row=>mod(row.reduce((a,b,i)=>a+b*s[i],0))), l=G.map(row=>mod(row.reduce((a,b,i)=>a+b*source[i],0)));
  let PE=r.E.map(([a,b],j)=>mod((+(a===r.x)- +(b===r.x))*D+p.reduce((t,u,k)=>t+v[j][k]*u,0)));
  let LE=v.map(q=>mod(q.reduce((t,i,k)=>t+i*l[k],0)));
  let Cov=v.map(va=>v.map(vb=>mod(mod(mod(G.reduce((a,row,i)=>a+va[i]*row.reduce((b,q,j)=>b+q*vb[j],0),0))*D)*inv[2])));
  let W=Array(15).fill(0);
  for(let [A,B,w]of partitions){
   let anti=[1];
   for(let j of B)anti=[...anti.map((a,i)=>mod(a*PE[j]+(anti[i-1]??0)*LE[j])),mod(anti[anti.length-1]*LE[j])];
   const [a,b,c,d]=A,P=j=>PE[j],V=(i,j)=>Cov[i][j];
   const real=[mod(mod(P(a)*P(b))*mod(P(c)*P(d))),
    mod(V(a,b)*mod(P(c)*P(d))+V(a,c)*mod(P(b)*P(d))+V(a,d)*mod(P(b)*P(c))+V(b,c)*mod(P(a)*P(d))+V(b,d)*mod(P(a)*P(c))+V(c,d)*mod(P(a)*P(b))),
    mod(V(a,b)*V(c,d)+V(a,c)*V(b,d)+V(a,d)*V(b,c))];
   for(let t=0;t<=4;t++)for(let k=0;k<=2;k++)W[3*t+k]=mod(W[3*t+k]+mod(w*anti[t])*real[k]);
  }
  for(let i=0;i<15;i++)polys[i].push(W[i]);
 }
 return polys.map(interpolate);
}
let q0=0, tests=0, sharp=0;
for(let {r,J,d} of records){
 let P=mixedCoeffs(r,J,1),min=Math.ceil((13*d+1)/2);
 for(let [i,p]of P.entries()){
  if(p.slice(0,min).some(x=>x))throw Error("mixed border mismatch ["+r.m+","+J+","+i+"]");
  if(i===14){if(p.some(x=>x))throw Error("mixed q0 mismatch");q0++;}
 }
 tests++;if(P.some(p=>p[min]))sharp++;
}
console.log(JSON.stringify({tests,q0,sharp}));
