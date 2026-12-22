const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));


const I=(a,b)=>[a[0],b[1]], pt=(a)=>[a,a], one=F(1), two=F(2), half=F(1,2), powh=(x,k)=>k<0?div(one,sq(x)):mul(pw(x,k),sq(x)); // k=-1,0,1,2,3
const CF=Array.from({length:3},(_,s)=>{let a=[F(1)];for(let j=0;j<384;j++)a.push(mul(a[j],F((3-2*(s+1)+2*j)*(1+2*j),4*(j+1)*(j+2))));return a;});
const clamp=z=>[z[0]<0n?0n:z[0],z[1]>Q?Q:z[1]];

const Cct=[0,960736,3806023,8426519,14644661,22221488,30865828,40245484,50000000,59754516,69134172,77778512,85355339,91573481,96193977,99039264,100000000]; // rational Chebyshev-like nodes
const Gcd=(a,b)=>b?Gcd(b,a%b):a<0n?-a:a;
const Rat=(n,d=1n)=>{let g=Gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g];};
const Ra=(a,b)=>Rat(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),Rm=(a,b)=>Rat(a[0]*b[0],a[1]*b[1]);
const CW=Cct.map((ci,i)=>{let p=[Rat(1n)];for(let j=0;j<Cct.length;j++)if(i!==j){let a=Rat(-BigInt(Cct[j]),BigInt(ci-Cct[j])),b=Rat(100000000n,BigInt(ci-Cct[j])),v=[...p.map(x=>Rm(a,x)),Rat(0n)];for(let k=0;k<p.length;k++)v[k+1]=Ra(v[k+1],Rm(b,p[k]));p=v;}return p.reduce((a,b,j)=>Ra(a,Rm(b,Rat(1n,BigInt(j+1)))),Rat(0n));});
if(CW.some(x=>x[0]<0n)||CW.reduce(Ra,Rat(0n))[0]!==CW.reduce(Ra,Rat(0n))[1])throw "quadrature weights";
function atSeries(t,sg){let t2=pw(t,2),z=F(0),x=t;for(let j=0;j<48;j++){z=add(z,mul(F(sg===1?1:(j%2?-1:1),2*j+1),x));x=mul(x,t2);}let e=F(1,10n**34n)[1];return add(z,[-e,e]);}
const PI=sub(mul(F(16),atSeries(F(1,5),-1)),mul(F(4),atSeries(F(1,239),-1))), LOG2=mul(F(2),atSeries(F(1,3),1));
function logNeg(w){let k=0,v=w;while(v[1]<Q||v[0]<Q/2n){if(v[0]>=Q/2n)break;v=mul(two,v);k++;}return sub(mul(F(k),LOG2),mul(F(2),atSeries(div(sub(v,one),add(v,one)),1)));}
const HCache=new Map();
function newHPoint(z){
 let key=z[0].toString();if(HCache.has(key))return HCache.get(key);
 let w=sub(one,z), h1,h2,h3;
 if(w[0]===0n){h1=div(F(4),PI);h2=div(mul(F(2),h1),F(3));h3=mul(F(4,5),h2);}
 else {
 let ln=logNeg(w), dn=sub(mul(F(4),LOG2),F(4)),c=one,r=one,hs=F(0),ds=F(0);
 let n=0;while(n<48){if(n>=6 && mul(F(400*(n+1)),r)[1]<F(1,10n**15n)[0])break;let q=mul(c,r),f=add(dn,ln);ds=add(ds,mul(q,f));hs=add(hs,mul(div(mul(q,w),F(n+1)),add(f,F(1,n+1))));dn=add(dn,F(2,(n+1)*(2*n+3)));c=mul(c,F((2*n+3)**2,4*(n+1)**2));r=mul(r,w);n++;}
 let err=F(1,10n**13n)[1];
 h1=div(sub(F(4),add(hs,[-err,err])),PI);
 let wd=div(mul(w,add(ds,[-err,err])),PI);
 h2=div(add(mul(sub(F(3),z),h1),mul(two,mul(z,wd))),F(3));
 h3=mul(F(2,5),add(mul(sub(F(3),z),h2),mul(half,mul(sub(z,one),h1))));
 }
 let out=[h1,h2,h3];HCache.set(key,out);return out;
}
function hyper(z,s){z=clamp(z);if(z[0]>=F(3,5)[1]){let A=newHPoint(pt(z[s===1?0:1]))[s-1],B=newHPoint(pt(z[s===1?1:0]))[s-1];return [A[0],B[1]];} // s=1,2,3; monotonic (integral representation)
 const coeff=CF[s-1],nn=z[1]<F(3,5)[0]?56:384; const calc=t=>{let a=coeff[nn];for(let j=nn-1;j>=0;j--)a=add(coeff[j],mul(t,a));return a;};
 const z0=pt(z[0]),z1=pt(z[1]), a=calc(s===1?z0:z1),b=calc(s===1?z1:z0);
 const powfast=(x,n)=>{let r=one;while(n){if(n&1)r=mul(r,x);n>>=1;if(n)x=mul(x,x);}return r;};
 const e0=nn===56?F(1,1000000000000)[1]:s===1?F(1,1152)[1]:s===2?F(1,6*384*384)[1]:F(1,384*384)[1];
 const err=mul([0n,e0],powfast(pt(z[1]),nn+1))[1];
 return [a[0]-(s===1?0n:err),b[1]+(s===1||s===3?err:0n)];
}

function terminalConstants(c, N){
 const k=1,g=v=>div(powh(add(one,v),1),sq(v)), gc=g(c);
 const co=[one],A=add(neg(half),c),B=c;
 for(let j=0;j<47;j++)co.push(div(add(mul(sub(A,mul(F(j),add(one,mul(two,c)))),co[j]),mul(sub(B,mul(F(j-1),c)),co[j-1]||F(0))),mul(F(j+1),add(one,c))));
 const c4=pw(c,4), a4=div(mul(gc,co[4]),c4);
 let tail=F(0);for(let j=3;j<=15;j++){let k=2*j-4;tail=add(tail,div(mul(co[2*j],pw(half,k)),F(k)));}
 let T=mul(F(8),div(mul(pw(F(4,3),4),pw(F(2,3),28)),sub(one,F(4,9))))[1];tail=add(tail,[0n,T]);
 let innerReg=mul(two,mul(div(gc,c4),tail));
 let out=F(0);for(let j=0;j<N;j++){
 let t=I(F(j,N),F(j+1,N)),u=div(t,sq(two)),u2=pw(u,2),v=sub(one,u2),x=mul(c,v), P=mul(gc,add(one,mul(co[2],pw(v,2))));
 let gu=add(mul(u,sub(mul(half,g(add(c,x))),P)),div(mul(half,powh(add(one,mul(c,u2)),1)),sq(c)));
 out=add(out,div(mul(mul(two,mul(sq(two),c)),gu),pw(x,5)));}
 return [a4,innerReg,mul(F(1,N),out)];
}

let c0=F(994,1000), c=I(c0,one), [a,b,m]=terminalConstants(c,1024);
let t0=sub(one,pw(c0,2)), log2D=add(LOG2,mul(half,logNeg(t0)));
let lhs=mul(t0,add(one,mul(F(9),add(add(mul(two,mul(a,log2D)),b),m))));
if(lhs[1]>=F(7,20)[0])throw "thin guard";
text({Q:String(Q),a4:a.map(String),inner:b.map(String),middle:m.map(String),lhs:lhs.map(String)});
