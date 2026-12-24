const rat=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}let u=a<0n?-a:a,v=b;while(v)[u,v]=[v,u%v];return[a/u,b/u];};
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]);
const r=(a,b=1)=>rat(BigInt(a),BigInt(b));
const pAdd=(a,b)=>a.map((v,i)=>add(v,b[i])),pMul=(a,b)=>a.map(v=>mul(v,b));
const pref=(n,p)=>{let r0=r(0);for(let j=1;j<n;j++)r0=add(r0,r(1,j**p));return r0;};
function sf(den){
 let V=[r(0),r(0)],cs=r(0);
 for(const a of new Set(den)){
  const e=den.filter(x=>x===a).length; if(e>2)throw Error("pole");
  const b=den.filter(x=>x!==a),D=b.reduce((x,y)=>x*BigInt(y-a),1n),N=BigInt(1-a);
  let h=rat(N,D),p=h,q=r(0);
  if(e===2){q=h;const Dp=b.reduce((R,_,i)=>R+b.filter((_,j)=>j!==i).reduce((x,y)=>x*BigInt(y-a),1n),0n);p=rat(D-N*Dp,D*D);}
  cs=add(cs,p);
  V=pAdd(V,[add(mul(p,mul(pref(a,1),r(-1))),mul(q,mul(pref(a,2),r(-1)))),q]);
 }
 if(cs[0]!==0n)throw Error("noncancelling poles");
 return V;
}
function out(k){
 let U1=[r(0),r(0)],U2=[r(0),r(0)];
 for(let i=0;i<k;i++)U1=pAdd(U1,pMul(sf([k+3,i+1,i+2,k-i,k-i+1]),r(2,k)));
 for(let i=0;i<k-1;i++)U2=pAdd(U2,pMul(sf([k+3,i+1,i+2,i+3,k-1-i,k-i,k+1-i]),r(8*(i+1)*(k-i-1),(k+1)*k*(k-1))));
 const U=pAdd(U1,U2),V=pAdd([r(2,k*(k+1)),r(0)],pMul(U,r(-3)));
 return {k,U1,U2,U,V};
}
const cert=[3,5,7,9,11,13].map(out);
if(cert.some(({V})=>V[1][0]!==0n))throw Error("odd tower zeta2 residue");
console.log("Pure holo odd tower:",cert.map(({k,V})=>[k,V[0].join("/")]));
