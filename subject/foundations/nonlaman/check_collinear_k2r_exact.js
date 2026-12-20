
const rat=(a,b=1n)=>{if(b<0n){a=-a;b=-b;}let u=a<0n?-a:a,v=b;while(v)[u,v]=[v,u%v];return[a/u,b/u];};
const add=(a,b)=>rat(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),mul=(a,b)=>rat(a[0]*b[0],a[1]*b[1]),div=(a,b)=>mul(a,rat(b[1],b[0]));
const r=(a,b=1)=>rat(BigInt(a),BigInt(b));
const p=(a=0,b=0,c=0,d=0)=>[r(a),r(b),r(c),r(d)];
const pAdd=(a,b)=>a.map((v,i)=>add(v,b[i])),pMul=(a,b)=>a.map(v=>mul(v,b)),pMinus=(a,b)=>pAdd(a,pMul(b,r(-1)));
const H=new Map([[0,p()],[-1,p(0,0,0,-2)]]);
function g(k){if(!H.has(k))H.set(k,pAdd(g(k-2),[r(2,k),r(0),r(0),r(0)]));return H.get(k);}
// a and b are twice the shifted index.
function rr(a,b){return pMul(pMinus(g(b),g(a)),r(2,b-a));}
function shift(a){
 const a1=r(2,a+2),z2Less=p(-1,1),t0=pMul(z2Less,mul(r(-1),a1));
 if(a===0)return pAdd(t0,p(-1,0,1));
 const inv=r(2,a);
 return pAdd(pAdd(t0,pMul(pMinus(g(a),[add(r(1),mul(r(-1),a1)),r(0),r(0),r(0)]),mul(r(-1),mul(inv,inv)))),pMul(z2Less,inv));
}

function ps(N,D,c){
 let V=p(),ss=r(0);
 for(const a of new Set(D)){
  const m=D.filter(t=>t===a).length,X=D.filter(x=>x!==a);
  const P=N.reduce((v,x)=>mul(v,r(x-a,2)),c),
        Z=X.reduce((v,x)=>mul(v,r(x-a,2)),r(1));
  let b=div(P,Z),e=r(0);
  if(m===2){
   e=b;
   const Pp=N.reduce((v,x,i)=>add(v,N.filter((_,k)=>k!==i).reduce((b,x)=>mul(b,r(x-a,2)),c)),r(0));
   const Zp=X.reduce((v,x,i)=>add(v,X.filter((_,k)=>k!==i).reduce((b,x)=>mul(b,r(x-a,2)),r(1))),r(0));
   b=div(add(mul(Pp,Z),mul(mul(P,Zp),r(-1))),mul(Z,Z));
   if(a%2)throw Error("unexpected half double pole");
   const z2=Array.from({length:a/2},(_,i)=>i+1).reduce((v,i)=>add(v,r(1,i*i)),r(0));
   V=pAdd(V,pMul([mul(r(-1),z2),r(1),r(0),r(0)],e));
  }
  V=pMinus(V,pMul(g(a),b));ss=add(ss,b);
 }
 if(ss[0]!==0n)throw Error("noncancelled harmonic pole");
 return V;
}
function next(r0){
 const N=[0,2,4];let U=p(),V=p();
 for(let ell=1;ell<r0;ell++){
  U=pAdd(U,ps(N,[2*(r0+1),2*(r0+2),r0,r0+1,2*ell],r(1,r0-1)));
  U=pAdd(U,ps(N,[2*(r0+1),2*(r0+2),r0+1,r0+2,2*(ell+1)],r(-1,r0-1)));
 }
 for(let ell=1;ell<r0-1;ell++)for(let q=0;q<3;q++){
  V=pAdd(V,ps(N,[2*(r0+1),2*(r0+2),r0+q-1,r0+q,r0+q+1,2*(ell+q)],
      r(ell*(r0-1-ell)*[1,-2,1][q],r0*(r0-1)*(r0-2))));
 }
 return {r:r0,U,V,result:pMul(pAdd(U,V),r((-1)**(r0/2)))};
}
for (const q of [4,6,8,10,12,14,16].map(next)) console.log(q.r, ...q.result.map(y=>y.join("/")));
