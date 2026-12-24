# Two exact non-ear three-loop strata by nonparallel two-edge collapse

Use the bare pure \((2,0)\) low/low diamond plus pendant: ordered edges \((x,A),(A,y),(x,B),(B,y),(A,B),(y,r)\), terminals \(x,r\). Append the path \((x,w),(w,e)\), \(e=y\) or \(e=r\). Group complex-direction fibres in order \(A,B,y,w\). Canonical terminal orbits are respectively **766/15** and **5948/01**. They are not ear-decomposable: removing the only initially available degree-two vertex \(w\) leaves the old non-ear diamond. They are distinct from the previously evaluated dense 766/45.

Set \(X=\bar z,\ R^2=z\cdot\bar z>0,\ D_0=[X,\nu]\ne0,\ z\cdot\nu=0\) for terminal separation \(z\). Use sources \(\lambda_y=\alpha\nu,\lambda_A=\beta\nu,\lambda_B=0,\lambda_w=\varepsilon\nu\). The exact integrated leading coefficients are
\[
\begin{array}{ll}
e=y\ (766/15): & [\alpha\beta^2\varepsilon]\mathcal A=+D_0^4/(16R^8),\\
e=r\ (5948/01): & [\alpha\beta^2\varepsilon]\mathcal A=+D_0^4/(12R^8).
\end{array}
\]

For \(e=y\), first hold the low diamond terminals \(x,y\) fixed. The old diamond at lowest \(\beta^2\) gives its effective angular edge form times the squared transverse bracket and a shape-4 conductance density \(S^3dS\,d\mu\), with \(\int d\mu=K=1/24\). This is the same inner normal form used in [766/45](THREE_LOOP_NONEAR_766.md). The added scalar path gives one transverse bracket and shape-1 width. Its width **combines with the effective diamond width** by beta factor \(B(4,1)=1/4\), resulting in shape 5. Its ratio integral is 1, since the path source is already explicitly selected and does not enter the remaining cubic coefficient. Use both remaining widths as \(\sigma s,\sigma(1-s)\); the pendant has shape 2. The remaining Gaussian, \(y\)-source angular factor, and three harmonic brackets of the \(x-y\) drop leave \(\sigma^3s^4(1-s)^4e^{-\sigma R^2s(1-s)}\,d\sigma\,ds\), which integrates to \(6/R^8\). The extra fibre regrouping contributes minus, canceling the old negative base sign. The answer is \(+(6/4)K D_0^4/R^8\). This graph is coupled after fixing the terminals, not a product.

For \(e=r\), the added path shares just both fixed terminals: its coefficient is \(+D_0/R^2\) from the pure path. The base is \(-D_0^3/(12R^6)\); the extra grouped fibre sign minus gives the asserted positive coefficient. This is a non-ear stratum but is factorizing after fixing the terminals.

The following standalone exact Node replay computes both canonical IDs by permutation enumeration and checks the appended-path sign against the full original angular determinant in 32 distinct nonzero integer fixtures for each case. Its outputs are `{"end":3,"best":766,"terminals":[1,5],"checks":32,"nonzero":32}` and `{"end":5,"best":5948,"terminals":[0,1],"checks":32,"nonzero":32}`.

```javascript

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

function ang(X,E,I){
 const M=E.map(([a,b])=>{
  const w=sub(X[a],X[b]),h=I.map(j=>BigInt(+(j===a)- +(j===b)));
  return [...h.map(v=>v*w[1]),...h.map(v=>-v*w[0])];
 });
 return (-1n)**BigInt(E.length*(E.length-1)/2)*determinant(M);
}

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

const Core=[[0,1],[1,3],[0,2],[2,3],[1,2],[3,5]],V=[1,2,3];
for(let end of [3,5]){
 let side=[[0,4],[4,end]],E=[...Core,...side],m=E.reduce((s,[a,b])=>s|(1<<idx(a,b)),0);
 let best=32768,j=15;for(let p of shifts){let mm=relabel(m,p);if(mm<best){best=mm;j=p[idx(0,5)];}else if(mm===best)j=Math.min(j,p[idx(0,5)]);}
 let good=0;
 for(let k=1;k<=32;k++){
  const X=Array.from({length:6},(_,i)=>[BigInt(((i+2)**3+k*(i+5)**2)%157),BigInt(((i+2)**4+k*(i+2)**4)%199)]);
  const old=ang(X,Core,V), factor=det2(sub(X[0],X[end]),sub(X[4],X[end])), all=ang(X,E,[...V,4]);
  if(all!==-old*factor)throw Error("nonparallel angle sign");
  if(all)good++;
 }
 console.log(JSON.stringify({end,best,terminals:pair[j],checks:32,nonzero:good}));
}

```
