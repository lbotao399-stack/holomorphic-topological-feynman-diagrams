const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));



const one=F(1), I=(a,b)=>[a[0],b[1]];

const M=192;
const absmax=p=>max(p.map(abs));const qp=(x,n)=>{let a=one;while(n){if(n&1)a=mul(a,x);n>>=1;if(n)x=mul(x,x);}return a;};
function pols(s,sg){
 let p=Array.from({length:M+1},()=>F(0));let j0=sg===1?2*s-1:2*s-2;
 p[j0]=sg===1?(s===1?F(-1,2):F(-1,16)):(s===1?F(-1):F(-3,8));
 for(let j=j0;j<M;j++){
  let b=sg===1?1:3,alpha=sg===1?-1:1;
  p[j+1]=mul(p[j],F((2*j+alpha)*(2*j+3-4*s),2*(j+1)*(2*j+3+b-4*s)));
 }
 return p;
}

const N=8192,pol=[pols(1,1),pols(1,-1),pols(2,1),pols(2,-1)], tails=pol.map(p=>mul(F(M),[0n,absmax(p[M])])[1]), rows=[];
for(let i=0;i<N;i++){
 let u=I(F(i,N),F(i+1,N)),u2=pw(u,2),v=sub(mul(F(2),u2),one), v2=mul(v,v);if(v2[0]<0n)v2[0]=0n;if(v2[1]>Q)v2[1]=Q;
 let fac=qp([0n,min([Q,absmax(v)])],M+1)[1],pv=[];
 for(let m=0;m<4;m++){let P=F(0);for(let j=M;j>=0;j--)P=add(pol[m][j],mul(v,P));let e=mul([0n,fac],[0n,tails[m]])[1];pv.push(add(P,[-e,e]));}
 rows.push([u2,v2,...pv]);}
function Fw(w,der=false){
 let T=F(0);
 for(const [u2,v2,p3,m3,p5,m5] of rows){
  let plus=add(add(one,w),mul(sub(one,w),v2)), minus=add(sub(one,w),mul(add(one,w),v2));
  let e1=der?sub(mul(F(3,2),mul(p3,plus)),mul(F(45),p5)):sub(mul(F(18),p5),mul(plus,p3));
  let e2=der?sub(mul(F(3,2),mul(m3,minus)),mul(F(45),m5)):sub(mul(F(18),m5),mul(minus,m3));
  let A=div(e1,mul(pw(plus,der?3:2),sq(plus))),B=div(e2,mul(pw(minus,der?3:2),sq(minus)));
  T=add(T,mul(u2,der?mul(sub(one,v2),sub(A,B)):add(A,B)));}
 return mul(F(1,N),T);
}
for(const j of [630,640,646,650,655,660,670,750]){let z=Fw(F(j,1000));text({j,z:z.map(String),num:show(z)});}
let m=-1000n*Q;
for(let j=630;j<750;j+=2){let z=Fw(I(F(j,1000),F(j+2,1000)),true);m=max([m,z[1]]);if(z[1]>=0n)text({bad:j,z:z.map(String)});}
if(m>=0n)throw "derivative not negative";
for(const [j,sg] of [[630,1],[660,-1],[750,-1]]){let z=Fw(F(j,1000));if(sg===1?z[0]<=0n:z[1]>=0n)throw "sign bound";}
text({derivativeUpper:String(m)});

