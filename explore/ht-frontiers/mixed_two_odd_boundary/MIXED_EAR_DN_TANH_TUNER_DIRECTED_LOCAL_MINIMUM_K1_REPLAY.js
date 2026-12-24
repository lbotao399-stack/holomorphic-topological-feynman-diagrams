// Portable exact directed fixed-point certificate for pointwise B/x=1.
const P=1,ONE=[1,1],ZERO=[0,0],E=2**-48;
function dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}
const rat=(a,b=1)=>[dn(a/b),up(a/b)],add=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>add(a,neg(b));
function mul(x,y){let a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))]}
const div=(x,y)=>{if(y[0]<=0)throw Error('den');return mul(x,[dn(1/y[1]),up(1/y[0])])};
const bits=new DataView(new ArrayBuffer(8));
function dy(x){bits.setFloat64(0,x);const b=bits.getBigUint64(0),ex=Number((b>>52n)&2047n),ma=b&((1n<<52n)-1n);return [ex===0?ma:ma+(1n<<52n),ex===0?-1074:ex-1075]}
function leSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))<=b:a*a<=(b<<BigInt(-s))}
function geSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))>=b:a*a>=(b<<BigInt(-s))}
const sqrt=x=>{let a=Math.max(0,x[0]),b=Math.max(0,x[1]),l=Math.max(0,dn(Math.sqrt(a))),h=up(Math.sqrt(b));if(!leSquare(l,a)||!geSquare(h,b))throw Error('sqrt enclosure');return [l,h]};
const sq=x=>mul(x,x),pow=(x,n)=>n===0?ONE:mul(x,pow(x,n-1));
const min=Math.min,max=Math.max,clip=x=>[Math.max(x[0],0),Math.min(x[1],1)];

const sqr=x=>{let a=x[0],b=x[1];return [a<=0&&b>=0?0:Math.max(0,dn(Math.min(a*a,b*b))),up(Math.max(a*a,b*b))]};
function fsqrt(a,b){let A=Math.max(0,a),B=Math.max(0,b),l=dn(Math.sqrt(A)),h=up(Math.sqrt(B));l=Math.max(0,l);if(l&&!(l*l>2**-900&&l*l*(1+2**-47)<=A)&&!leSquare(l,A))throw Error('sqrt lower');if(!(h*h>2**-900&&h*h*(1-2**-47)>=B)&&!geSquare(h,B))throw Error('sqrt upper');return [l,h]}

const BETA=div(mul(rat(63),[rat(157,50)[0],rat(22,7)[1]]),rat(256));
let L,R,AL,AR,N,Pp,a,q0;
const ctrB=fsqrt(rat(1,7)[0],rat(1,7)[1]),ctrA=rat(3,7),ctrG=rat(1,3);
function vfun(n,c,side){if(n===0)return 0;if(c===0)return n>0?1:-1;let d=add(sqr([n,n]),sqr([c,c])),dd=fsqrt(d[0],d[1]);if(dd[0]<=0)return side?1:-1;let v=div([n,n],dd);return side?Math.min(1,v[1]):Math.max(-1,v[0]);}
function vbox(n,c){return [vfun(n[0],n[0]>=0?c[1]:c[0],0),vfun(n[1],n[1]>=0?c[0]:c[1],1)];}
function H(s,mode){let R=clip(sub(ONE,s)),q=sqr(R),root=fsqrt(R[0],R[1]);return mode===0?mul(sub(mul(rat(5),s),ONE),mul(q,root)):mul(sub(ONE,mul(rat(7),s)),mul(mul(q,R),root));}
function HB(v){return mul(v,pow(clip(sub(ONE,sqr(v))),3));}
function range(x,c,f){let l=f([x[0],x[0]]),r=f([x[1],x[1]]),mn=Math.min(l[0],r[0]),mx=Math.max(l[1],r[1]);for(let p of c)if(x[0]<=p[1]&&x[1]>=p[0]){let t=f(p);mn=Math.min(mn,t[0]);mx=Math.max(mx,t[1]);}return [mn,mx];}

function K1poly(v){return mul(v,sqr(clip(sub(ONE,sqr(v)))))}
function K1dens(v){let r=clip(sub(ONE,sqr(v)));return mul(sqr(r),fsqrt(r[0],r[1]))}
let rt5=fsqrt(rat(1,5)[0],rat(1,5)[1]);
function s2(p){let u=sub(p,ONE),u2=sqr(u),u3=mul(u,u2);
return div(add(add(rat(42),mul(rat(180),u)),add(mul(rat(261),u2),mul(rat(128),u3))),mul(rat(126),pow(p,6)))}
function calc(){let ans=ZERO,f1=add(ONE,mul(a,rat(1,2))),f12=sqr(f1),f13=pow(f1,3),f14=pow(f1,4),Y=Array.from({length:N},(_,i)=>{let y=clip([rat(i,N)[0],rat(i+1,N)[1]]),w=clip(sub(ONE,sqr(y))),den=mul(pow(w,4),sqrt(w));return [y,sqr(y),div(mul(rat(2),den),BETA)];});
for(let i=1;i<N;i++){
 let da=i*i+(N-i)**2,db=(i+1)**2+(N-i-1)**2,J=[(2*i<=N&&2*(i+1)>=N)?0.5:rat(Math.min(da,db),N*N)[0],rat(Math.max(da,db),N*N)[1]];
 let m=clip([rat(i*i,da)[0],rat((i+1)**2,db)[1]]),c0=rat(i*(N-i),da),c1=rat((i+1)*(N-i-1),db),c=clip([Math.min(c0[0],c1[0]),(2*i<=N&&2*(i+1)>=N)?0.5:Math.max(c0[1],c1[1])]),m1=clip(sub(ONE,m));
 let F=add(q0,mul(a,m)),F2=pow(F,2),F3=pow(F,3),S=add(add(F3,mul(F2,f1)),add(mul(F,f12),f13));
 let A1;
 if(i===N-1){let ll=rat(1,N-1);A1=div(mul(rat(3),mul(a,mul(S,[0,ll[1]]))),J);}
 else A1=div(mul(rat(3),mul(a,mul(S,m1))),mul(J,c));
 let B2=div(mul(rat(3),mul(a,F3)),J);
 let pl=add(Pp,m),mi=sub(Pp,m);
 for(let j=0;j<N;j++){
   let [y,y2,w]=Y[j],vp=vbox(mul(y,pl),c),vm=vbox(mul(y,mi),c);
   let x=add(range(vp,[rt5,neg(rt5)],K1poly),range(vm,[rt5,neg(rt5)],K1poly));
   let term1=mul(mul(A1,y2),x);
   let term2=mul(mul(B2,y),sub(range(vm,[ZERO],K1dens),range(vp,[ZERO],K1dens)));
   ans=add(ans,mul(w,add(term1,term2)));
 }
}
let m0=rat(1,1+(N-1)**2),sep=sub(Pp,m0),cap=div(rat(3,10),sqr(sep)),err1=mul(m0,mul(rat(2),mul(cap,pow(f1,4))));
let err2=div(mul(rat(3),mul(a,mul(f13,rat(1,N)))),rat(1,2)); // full y-average <=1 under beta, theta-J >=1/2
let R0=neg(s2(add(ONE,Pp)));
if(R>10000){let plus=s2(Pp);R0=L>=10000?sub(R0,plus):[sub(R0,plus)[0],R0[1]];}
let base=mul(f14,R0),err=add(err1,err2);
return add(base,add(mul(ans,rat(1,N*N)),[-err[1],err[1]]));
}
const rows=[[9000,9000,420,560,192,1747,8271],[9000,9200,420,560,192,1579,8596],[9200,9400,420,560,192,1672,8701],[9400,9600,420,560,192,1764,8809],[9600,9800,420,560,192,1852,8920],[9800,10000,420,560,192,1936,9016],[10000,10200,420,560,192,-7805,2617],[10200,10400,420,560,192,-7531,2576],[10400,10600,420,560,192,-7269,2508],[10600,10800,420,560,192,-7018,2442],[10800,11000,420,560,192,-6779,2378],[11000,11200,420,560,192,-6551,2316],[11200,11400,420,560,192,-6334,2256],[11400,11600,420,560,192,-6126,2198],[11600,11800,420,560,192,-5928,2142],[11800,12000,420,560,192,-5739,2089],[12000,12200,420,560,192,-5558,2037],[12200,12400,420,560,192,-5385,1987],[12400,12600,420,560,192,-5220,1939],[12600,12800,420,560,192,-5061,1893],[12800,13000,420,560,192,-4910,1848],[13000,13200,420,560,192,-4765,1805],[13200,13400,420,560,192,-4626,1764],[13400,13600,420,560,192,-4493,1723],[13600,13800,420,560,192,-4365,1685],[13800,14000,420,560,192,-4243,1647],[14000,14200,420,560,192,-4125,1611],[14200,14400,420,560,192,-4012,1576],[14400,14600,420,560,192,-3904,1542],[14600,14800,420,560,192,-3800,1510],[14800,15000,420,560,192,-3700,1478]];
let args=process.argv.slice(2);if(process.argv[1]&&/^\d+$/.test(process.argv[1]))args=process.argv.slice(1);
for(const id of args.length?args.map(Number):rows.map((_,i)=>i+1)){let l,u;[L,R,AL,AR,N,l,u]=rows[id-1];Pp=[rat(L,10000)[0],rat(R,10000)[1]];a=[rat(AL,1000)[0],rat(AR,1000)[1]];q0=sub(ONE,mul(rat(1,2),a));const v=calc();if(v[0]<=rat(l,10000)[1]||v[1]>=rat(u,10000)[0])throw Error("table row "+id);console.log(JSON.stringify([id,v]));}
