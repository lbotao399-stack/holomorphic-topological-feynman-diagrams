const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));



const one=F(1), I=(a,b)=>[a[0],b[1]];

const M=192;
const absmax=p=>max(p.map(abs));const qp=(x,n)=>{let a=one;while(n){if(n&1)a=mul(a,x);n>>=1;if(n)x=mul(x,x);}return a;};
function pols(s,sg){
 let p=Array.from({length:M+1},()=>F(0));let j0=sg===1?2*s-1:2*s-2;
 p[j0]=sg===1?(s===1?F(-1,2):s===2?F(-1,16):F(-7,256)):(s===1?F(-1):s===2?F(-3,8):F(-35,128));
 for(let j=j0;j<M;j++){
  let b=sg===1?1:3,alpha=sg===1?-1:1;
  p[j+1]=mul(p[j],F((2*j+alpha)*(2*j+3-4*s),2*(j+1)*(2*j+3+b-4*s)));
 }
 return p;
}


const N=8192,pol=[pols(1,1),pols(1,-1),pols(2,1),pols(2,-1),pols(3,1),pols(3,-1)], tails=pol.map(p=>mul(F(M),[0n,absmax(p[M])])[1]), rows=[];
for(let i=0;i<N;i++){
 let u=I(F(i,N),F(i+1,N)),u2=pw(u,2),v=sub(mul(F(2),u2),one), v2=mul(v,v);if(v2[0]<0n)v2[0]=0n;if(v2[1]>Q)v2[1]=Q;
 let fac=qp([0n,min([Q,absmax(v)])],M+1)[1],pv=[];
 for(let m=0;m<6;m++){let P=F(0);for(let j=M;j>=0;j--)P=add(pol[m][j],mul(v,P));let e=mul([0n,fac],[0n,tails[m]])[1];pv.push(add(P,[-e,e]));}
 rows.push([u2,v2,...pv]);}
function Aw(w){
 let T=F(0);
 const A=(D,p,q,r)=>div(add(add(mul(F(-300),r),mul(F(132),mul(D,q))),mul(F(-3),mul(pw(D,2),p))),mul(pw(D,3),sq(D)));
 for(const [u2,v2,p3,m3,p5,m5,p7,m7] of rows){
  let plus=add(add(one,w),mul(sub(one,w),v2)), minus=add(sub(one,w),mul(add(one,w),v2));
  T=add(T,mul(u2,add(A(plus,p3,p5,p7),A(minus,m3,m5,m7))));}
 return mul(F(1,N),T);
}
for(const j of [630,645,660,-950,-940,-930]){
 let z=Aw(F(j,1000));text({j,num:show(z),z:z.map(String)});
}
let hi=-1000n*Q,lo=1000n*Q;
for(let j=630;j<660;j++){let z=Aw(I(F(j,1000),F(j+1,1000)));hi=max([hi,z[1]]);lo=min([lo,z[0]]);if(z[0]<=0n&&z[1]>=0n)text({bad:j,z:z.map(String)});}
if(hi>=0n)throw "high next coefficient";text({lo:String(lo),hi:String(hi),num:show([lo,hi])});

