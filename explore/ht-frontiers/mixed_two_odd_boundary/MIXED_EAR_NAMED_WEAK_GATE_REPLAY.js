// Exact arithmetic replay of gate inequalities, physical labels, and compact matrix coercivity.
// It does not replace the analytic face, Gaussian, or native density derivations.
const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3],[0,4],[4,1],[6,5],[5,0],[6,0]];
const E=edges.slice(0,6),S=[-1,1];
const A=(a,b,g)=>[a*b,a*g,-b*g,a,b,g,1,-1,1,1,-1];
let labelCount=0;
for(const a of S)for(const b of S)for(const g of S){
 const x=A(a,b,g);labelCount++;
 for(let v=0;v<6;v++){
  const degree=edges.filter(([s])=>s===v).length;
  const prod=edges.reduce((z,[s,t],i)=>s===v||t===v?z*x[i]:z,1);
  if(prod!==(-1)**(degree+1+Number(v===0||v===4)))throw Error("physical parity");
 }
}
if(labelCount!==8)throw Error("label census");
function sw(set,v){let o=new Set(set);E.forEach(([a,b],j)=>{if(a===v||b===v){if(o.has(j))o.delete(j);else o.add(j);}});return [...o].sort((a,b)=>a-b);}
for(const [start,v,end] of [[[3,4],1,[0]],[[3,5],2,[1]],[[4,5],3,[2]]]){
 if(String(sw(start,v))!==String(end))throw Error("native gauge");
}
function det(m){if(!m.length)return 1n;return m[0].reduce((z,x,i)=>z+(i%2?-1n:1n)*x*det(m.slice(1).map(r=>r.filter((_,j)=>j!==i))),0n)}
const dets=[];
for(const reflected of [1,2,3,4]){
 const M=Array.from({length:4},()=>Array(4).fill(0n));
 for(let j=1;j<6;j++){const [a,b]=E[j],o=j===reflected?16n:-16n;M[a][a]+=16n;M[b][b]+=16n;M[a][b]+=o;M[b][a]+=o;}
 for(let j=0;j<4;j++)M[j][j]-=1n;
 const minors=Array.from({length:4},(_,j)=>det(M.slice(0,j+1).map(r=>r.slice(0,j+1))));
 if(minors.some(x=>x<=0n))throw Error("uniform signed coercivity");
 dets.push(minors.map(String));
}
// w∈[15/16,17/16], u≤2/eps, q≤2 eps, r≤2.
// u q (1+w)^2 + u(1+r)(1-w)^2 ≤ 4(33/16)^2+6/16 < 19.
if(4n*33n**2n+96n>=19n*16n**2n)throw Error("active exponent");
if(11n**19n>=2n**29n*4n**19n)throw Error("exp(19) bound via e<11/4");
if(2n*4n**5n>2n**11n||29+12+2>=45)throw Error("active retained gap");
if(4*(2*2*3+8*5)>=2**9||9-128/2!==-55)throw Error("bounded marker error");
if(2**-45-2**-55<=2**-46)throw Error("net active gap");
console.log(JSON.stringify({labelCount,signedCoercivity:"matrix > I/16",minors:dets,activeLower:"2^-46 epsilon",markerScale:"2^128 A",threshold:"epsilon < min(1/16,(2^-47 m_D/C_D)^2)"}));
