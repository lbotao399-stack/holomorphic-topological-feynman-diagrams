const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));



const one=F(1), I=(a,b)=>[a[0],b[1]];

const absIv=a=>[0n,max(a.map(abs))];
for(const K of [3,4,5,6,7,8])for(const sg of [1,-1]){
 const f=sg===1?-1:1,b=sg===1?1:3,j0=sg===1?K-2:K-3;
 const cp=[F(-1,2),F(-1,8),F(-1,16),F(-5,128),F(-7,256),F(-21,1024)];
 const cm=[F(-1),F(-1,2),F(-3,8),F(-5,16),F(-35,128),F(-63,256)];
 let p=(sg===1?cp:cm)[j0-(sg===1?1:0)],sum=absIv(p);
 for(let j=j0;j<6;j++){p=mul(p,F((2*j+f)*(2*j+5-2*K),2*(j+1)*(2*j+5+b-2*K)));sum=add(sum,absIv(p));}
 let up=add(sum,mul(F(6),absIv(p)))[1];text([K,sg,String(up),Number(up)/Number(Q)]);if(up>=F(8)[0])throw "coeff bound";}

