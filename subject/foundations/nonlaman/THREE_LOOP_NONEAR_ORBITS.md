# The fifteen non-ear pinned-Laman three-loop scalar terminal orbits

Scope: connected simple graphs on six vertices with eight edges in form dimension two, two unordered fixed terminal vertices. Use lexicographic edge index order ((01),(02),ldots,(45)) and the lowest integer edge mask in each orbit under (S_6). For each graph use the lowest terminal edge index under graph automorphisms. “Non-ear” means no degree-two ear order starting from the fixed pair, not necessarily no degree-two internal vertex in the original graph. This census concerns **generic unintegrated angular survival only**; compact Gaussian-first integration exists by the universal theorems, but generic angular nonzero does not imply integrated nonzero.

| graph mask | canonical edges | terminal pair | initially degree-two internal vertices |
|---:|---|---|---|
| 763 | 01,02,04,05,12,13,14,23 | 35 | 4 |
| 766 | 02,03,04,05,12,13,14,23 | 15 | 4 |
| 766 | 02,03,04,05,12,13,14,23 | 45 |  |
| 955 | 01,02,04,05,12,14,15,23 | 34 | 5 |
| 1751 | 01,02,03,05,13,14,23,24 | 45 |  |
| 1781 | 01,03,05,12,13,14,23,24 | 25 | 4 |
| 1781 | 01,03,05,12,13,14,23,24 | 45 |  |
| 1788 | 03,04,05,12,13,14,23,24 | 15 |  |
| 1788 | 03,04,05,12,13,14,23,24 | 35 |  |
| 1885 | 01,03,04,05,13,15,23,24 | 25 | 4 |
| 1916 | 03,04,05,12,13,15,23,24 | 45 |  |
| 2012 | 03,04,05,13,14,15,23,24 | 25 |  |
| 5911 | 01,02,03,05,15,23,24,34 | 14 | 5 |
| 5941 | 01,03,05,12,15,23,24,34 | 45 |  |
| 5948 | 03,04,05,12,15,23,24,34 | 01 | 5 |

Seven candidates allow one immediate conditional two-edge collapse, leaving eight with no original interior degree-two vertex. In \((0,2)\) all vanish after position integration, like every bare scalar graph of that type. In pure \((2,0)\), seven of these orbits now have exact integrated nonzero witnesses: [763/35](THREE_LOOP_NONEAR_763.md), [766/45](THREE_LOOP_NONEAR_766.md), [1781/25 and 5911/14](DIAMOND_CURRENT_DISTRIBUTION.md#additional-non-ear-three-loop-orbits-obtained), [955/34](THREE_LOOP_NONEAR_955.md), and [766/15 and 5948/01](THREE_LOOP_NONEAR_NONPARALLEL.md). The last of these factorizes after fixing terminals; the 955/34 witness carries a longitudinal source. [1885/25](THREE_LOOP_NONEAR_1885.md) has a positive root-source quartic, and [six dense strata](THREE_LOOP_NONEAR_DENSE_SIGNS.md) have sign-definite integrated quartics. Thus 14 of the 15 strata have an integrated witness; only [2012/25](THREE_LOOP_NONEAR_2012_OPEN.md) remains open in this pure-sector list. The dense and root-source witnesses certify nonzero values, not special-constant evaluations.

Standalone reproducibility: output directly matches the rows above. It enumerates graph and terminal automorphism orbits, proves any deleted case fails the sparsity test or has an ear order, and uses the separate pinned-Laman equivalence for angular survival.

```javascript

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


const row=cases.filter(x=>!overfull(x)&&!x.ear).map(x=>[x.m,x.E.map(e=>e.join("")).join(","),""+x.x+x.z,[0,1,2,3,4,5].filter(j=>j!==x.x&&j!==x.z&&x.E.filter(e=>e.includes(j)).length===2).join(",")]);
if(row.length!==15)throw Error("non-ear classification count");
for(const x of row)console.log(x.join(" | "));

```
