const E=[[0,1],[1,4],[0,2],[2,4],[1,3],[3,2],[0,3]];
const M=[1,2,4,8,16,32,64];
const pc=a=>a.toString(2).replaceAll("0","").length;
function bases(identify){
 let bb=[], verts=identify?4:5;
 for(let a=1;a<128;a++){
  if(pc(a)!==verts-1)continue;
  const f=Array.from({length:5},(_,i)=>i);
  const find=x=>f[x]===x?x:find(f[x]);
  if(identify)f[4]=0;
  let ok=true;
  for(let i=0;i<7;i++)if(a>>i&1){
   let w=find(E[i][0]),v=find(E[i][1]);if(w===v){ok=false;break;}f[w]=v;
  }
  if(ok)bb.push(a);
 }
 return bb;
}
const D=bases(true),F=bases(false);
const val=(bases,J)=>Math.min(...bases.map(a=>pc(a&J)));
const d=(J,i)=>J>>i&1;
function Nval(J){
 let a=d(J,0),b=d(J,1),c=d(J,2),d0=d(J,3),e=d(J,4),f=d(J,5),g=d(J,6);
 let A=Math.min(a,b,e),B=Math.min(c,d0,f),CU=Math.min(B+Math.min(g,e),f+Math.min(c,d0));
 return a+b+c+d0+e+f+CU+e+f+g+d0+Math.min(e+b+B,f+d0+A);
}
const margins=Array.from({length:126},(_,i)=>i+1).map(j=>[j,pc(j)+Nval(j)-2*val(D,j)-4*val(F,j)]);
if(margins.some(q=>q[1]<=0))throw Error("nonpositive rate");
const counts={};for(let [j,v] of margins)counts[v]=(counts[v]??0)+1;
console.log(JSON.stringify({D:D.length,F:F.length,counts}));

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

const evalP=(bases,g)=>bases.reduce((s,k)=>s+g.reduce((p,v,i)=>p*((k>>i&1)?v:1n),1n),0n);
const dp=(R,col,x)=>determinant(R.map((row,i)=>row.map((a,j)=>j===col?x[i]:a)));
const allE=[[0,1],[1,5],[0,2],[2,5],[1,3],[3,2],[0,4],[4,3]];
let controls=0, angularNonzero=0;
for(let i=1n;i<=100n;i++){
 const vals=Array.from({length:7},(_,j)=>1n+(i*BigInt((j+3)**2)+BigInt(j))%47n);
 const [a,b,c,d,e,f,g]=vals,A=a+b+e,B=c+d+f;
 const L=[[A,0n,-e],[0n,B,-f],[-e,-f,g+e+f]],T=determinant(L);
 const QT=[0,1,2].map(j=>dp(L,j,[1n,0n,0n]));
 const PT=[0,1,2].map(j=>dp(L,j,[a,c,g]));
 if(T!==evalP(D,vals) || QT[0]!==B*(g+e)+f*(c+d) || QT[1]!==e*f ||
    T-PT[2]!==e*b*B+f*d*A ||
    (PT[0]-PT[1])*(QT[2]-QT[1])-(PT[2]-PT[1])*(QT[0]-QT[1])!==-g*d*T) throw Error("joint Gaussian response");
 const full=[[a+c+g,-a,-c,-g],[-a,...L[0]],[-c,...L[1]],[-g,...L[2]]];
 if(determinant(full)!==evalP(F,vals))throw Error("tree vs conductance");
 // Consider the exact auxiliary Y Schur width scale 2g+2g.
 const ZZ=[[2n*T,0n],...[0,1,2].map(j=>[2n*PT[j],2n*QT[j]]),[T+PT[2],QT[2]+T],[0n,0n]];
 const rows=allE.map(([a,b])=>{
   const z=sub(ZZ[a],ZZ[b]),inc=[1,2,3,4].map(k=>BigInt(+(a===k)- +(b===k)));
   return [...inc.map(x=>x*z[1]),...inc.map(x=>-x*z[0])];
 });
 const value=determinant(rows), expected=det2(ZZ[0],ZZ[1])*det2(ZZ[0],ZZ[2])*
     det2(sub(ZZ[1],ZZ[2]),sub(ZZ[3],ZZ[2]))*
     det2(sub(ZZ[0],ZZ[3]),sub(ZZ[4],ZZ[3]));
 if(value!==expected || value>=0n)throw Error("cross-path angular sign");
 controls++;if(value!==0n)angularNonzero++;
}
console.log(JSON.stringify({controls,angularNonzero}));

{
function allNval(J){
 let a=d(J,0),b=d(J,1),c=d(J,2),d0=d(J,3),e=d(J,4),f=d(J,5),g=d(J,6);
 let A=Math.min(a,b,e),B=Math.min(c,d0,f);
 let CU=Math.min(B+Math.min(g,e),f+Math.min(c,d0)),CV=Math.min(A+Math.min(g,f),e+Math.min(a,b));
 let U=Math.min(CU,e+f,e+B),V=Math.min(e+f,CV,f+A);
 let wL=Math.min(g+d0,g+b,a+d0,b+c), wQ=Math.min(g,c,d0,a,b);
 let yL=Math.min(e+b+B,f+d0+A), yQ=Math.min(e+B,f+A,A+B);
 return [a+b+c+d0+e+f+U+V,wL,wQ,yL,yQ];
}
const counts={};for(let w of [0,1])for(let y of [0,1]){
 let key=""+w+y,jt=4-w-y,x={};
 for(let J=1;J<127;J++){
  let [base,wL,wQ,yL,yQ]=allNval(J);
  let m=pc(J)+base+(w?wQ:wL)+(y?yQ:yL)-(6-jt)*val(D,J)-jt*val(F,J);
  if(m<1)throw Error("nonpositive all-source sector margin");
  x[m]=(x[m]??0)+1;
 }
 counts[key]=x;
}
console.log(JSON.stringify(counts));
}

{
const mul=(n,a)=>a.map(x=>n*x), add=(a,b)=>a.map((x,i)=>x+b[i]);
const cm=[[0,1],[1,5],[0,2],[2,5],[1,3],[3,2],[0,4],[4,3]];
const cr=(R,col,x)=>determinant(R.map((row,i)=>row.map((a,j)=>j===col?x[i]:a)));
let checked=0,nonzero=0;
for(let i=1n;i<=100n;i++){
 const [a,b,c,d,e,f,g]=Array.from({length:7},(_,j)=>1n+(i*BigInt((j+3)**2)+BigInt(j))%29n);
 const A=a+b+e,B=c+d+f;
 const L=[[A,0n,-e],[0n,B,-f],[-e,-f,g+e+f]],D=determinant(L);
 const V=[a,c,g],z=[i%29n+2n,i%23n+7n];
 const C=Array.from({length:3},(_,j)=>[(i*BigInt(j+2))%31n-12n,(i*BigInt((j+4)**2))%37n-15n]);
 const Y=[(i%13n-4n)*2n,(i%17n-6n)*2n], G=[0,1,2].map(j=>[cr(L,j,C.map(v=>v[0])),cr(L,j,C.map(v=>v[1]))]);
 const P=[0,1,2].map(j=>cr(L,j,V));
 const pu=det2(z,G[0]),pv=det2(z,G[1]);
 const w1=-g*d*det2(z,C[0])+g*b*det2(z,C[1])+(a*d-b*c)*det2(z,C[2]);
 const w2=-g*det2(C[0],C[1])+(c+d)*det2(C[0],C[2])-(a+b)*det2(C[1],C[2]);
 const y1=(e*b*B+f*d*A)*det2(z,Y),y2=-det2(G[2],Y);
 const scale=8n*g*D;
 let X=[mul(scale,z),...P.map((p,j)=>mul(8n*g,add(mul(p,z),G[j])))];
 X.push(add(mul(4n*g,add(mul(D,z),add(mul(P[2],z),G[2]))),mul(2n*D,Y)));
 X.push([0n,0n]);
 const angular=cm.map(([a,b])=>{
  const z=sub(X[a],X[b]),I=[1,2,3,4].map(j=>BigInt(+(a===j)- +(b===j)));
  return [...I.map(i=>i*z[1]),...I.map(i=>-i*z[0])];
 });
 const act=determinant(angular);
 if(act*4n*g*D**4n!==scale**8n*pu*pv*(w1+w2)*(y1+y2))throw Error("all-source 8x8 mismatch "+i);
 if(act!==0n)nonzero++;
 checked++;
}
console.log([checked,nonzero]);
}
