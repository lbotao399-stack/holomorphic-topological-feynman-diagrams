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
// Positive atanh series on [0,1/3]; exact monotone tail enclosure.
function atsmall(x){let z=sqr(x),p=x,sum=ZERO;for(let i=0;i<20;i++){sum=add(sum,mul(p,rat(1,2*i+1)));p=mul(p,z);}return [sum[0],up(sum[1]+div(p,mul(rat(41),sub(ONE,z)))[1])]}
const atThird=atsmall(rat(1,3));
function logisticNode(i,N){if(i===N)return null;if(i===0)return ZERO;const pp=N+i,qq=N-i;let k=0;while(qq*2**(k+1)<=pp)k++;let y=qq*2**k;return add(mul(rat(k),atThird),atsmall(rat(pp-y,pp+y)));}
// I_n(u)=integral in v=u/sqrt(1+u²) of (1-v²)^(n-3/2).
const TAB=16384,IT3=[ZERO],IT4=[ZERO];
function gf(i){let yy=clip(sub(ONE,rat(i*i,TAB*TAB))),f3=mul(yy,sqrt(yy));return [f3,mul(f3,yy)]}
for(let i=1,prev=gf(0);i<=TAB;i++){let cur=gf(i);for(let j=0;j<2;j++){let it=j?IT4:IT3,r=it[i-1];it.push([dn(r[0]+dn(cur[j][0]/TAB)),up(r[1]+up(prev[j][1]/TAB))]);}prev=cur;}
function lookup(x,T){if(x===0)return ZERO;if(x<0)return neg(lookup(-x,T));let i=Math.min(TAB,Math.max(0,Math.floor(dn(x*TAB)))),j=Math.min(TAB,Math.ceil(up(x*TAB)));return [T[i][0],T[j][1]];}
function vv(n,c,upper){if(n===null)return upper?1:-1;if(n===0)return 0;if(c===0)return n>0?1:-1;
let ns=mul([n,n],[n,n]),cs=mul([c,c],[c,c]),d=add(ns,cs);
let ss=fsqrt(d[0],d[1]);if(ss[0]<=0)return upper?1:-1;let v=div([n,n],ss);return upper?Math.min(1,v[1]):Math.max(-1,v[0]);}
function vbox(n,c){let a=n[0],b=n[1];return [vv(a,a!==null&&a>=0?c[1]:c[0],false),vv(b,b!==null&&b>=0?c[0]:c[1],true)]}
function moments(v){let x=clip(sub(ONE,sqr(v))),x2=sqr(x),x15=mul(x,fsqrt(x[0],x[1])),x3=mul(x,x2);
const val=t=>mul([t,t],sub(rat(3,2),mul(rat(1,2),mul([t,t],[t,t]))));
let S=[val(v[0])[0],val(v[1])[1]],J3=[lookup(v[0],IT3)[0],lookup(v[1],IT3)[1]],J4=[lookup(v[0],IT4)[0],lookup(v[1],IT4)[1]];
return [x15,x2,x3,S,J3,J4];}
let L,R,AL,AR,N,Delta; const SRC=[];
function test(){let Ca=ZERO,Cb=ZERO,DR=SRC.map(x=>ZERO),CQ=SRC.map(x=>ZERO);
let ys=Array.from({length:N},(_,j)=>{let y=clip([rat(j,N)[0],rat(j+1,N)[1]]),w=clip(sub(ONE,sqr(y))),w4=pow(w,4);return [y,w,sqrt(w),mul(w4,sqrt(w))]});
let zp=Array.from({length:N+1},(_,j)=>logisticNode(j,N));
let zz=Array.from({length:N},(_,j)=>[Math.max(0,mul(Delta,zp[j])[0]),j===N-1?(R===0?0:null):mul(Delta,zp[j+1])[1]]);
let Zero=rat(0),aL=rat(AL,1000),aR=rat(AR,1000),half=rat(1,2),tw=rat(2),three=rat(3);
for(let i=0;i<N;i++){
 let xl=i/N,xh=(i+1)/N;let X=clip([rat(i,N)[0],rat(i+1,N)[1]]),xm=clip(sub(ONE,X)),Jmin=(2*i<=N&&2*(i+1)>=N)?0.5:rat(Math.min(i*i+(N-i)**2,(i+1)**2+(N-i-1)**2),N*N)[0],Jmax=rat(Math.max(i*i+(N-i)**2,(i+1)**2+(N-i-1)**2),N*N)[1],J=[Jmin,Jmax];
 let theta=clip([rat(i*i,i*i+(N-i)**2)[0],rat((i+1)**2,(i+1)**2+(N-i-1)**2)[1]]),m=clip(sub(ONE,theta));let e1=rat(i*(N-i),i*i+(N-i)**2),e2=rat((i+1)*(N-i-1),(i+1)**2+(N-i-1)**2);let c=clip([Math.min(e1[0],e2[0]),(2*i<=N&&2*(i+1)>=N)?0.5:Math.max(e1[1],e2[1])]),U=sub(half,theta),S2=div(tw,J),S1=mul(c,S2);
 let fL=add(ONE,mul(aL,U)),fR=add(ONE,mul(aR,U)),fL3=pow(fL,3),fR3=pow(fR,3);
 let F=SRC.map(a=>{let f=add(ONE,mul(a,U)),f3=pow(f,3);return [a,f,f3,mul(rat(4),mul(U,f3)),mul(tw,add(f3,mul(three,mul(a,mul(U,pow(f,2))))))]});
 for(let j=0;j<N;j++){
  let [y,w,sw,ww]=ys[j],c1=mul(y,S2),wwc=mul(ww,c1),wws=mul(ww,S1);
  let ns=mul(y,m);
  for(let k=0;k<N;k++){
   let z=zz[k],lo=mul(y,[z[0],z[0]])[0],hi=z[1]===null?null:mul(y,[z[1],z[1]])[1];
   let vm=vbox([hi===null?null:dn(ns[0]-hi),up(ns[1]-lo)],c),vp=vbox([dn(ns[0]+lo),hi===null?null:up(ns[1]+hi)],c);
   let Xp=moments(vp),Xm=moments(vm),[L15,L2,L3,S,I3,I4]=Xp.map((x,k)=>mul(half,add(x,Xm[k])));
   let Hc=mul(wwc,L15),hc=mul(wws,S);
   Ca=add(Ca,mul(fL3,sub(mul(fL,Hc),mul(mul(tw,aL),hc))));
   Cb=add(Cb,mul(fR3,sub(mul(fR,Hc),mul(mul(tw,aR),hc))));

  }
 }
}
const volume=rat(1,N**3);
return [mul(Ca,volume)[0],mul(Cb,volume)[1]];}
const rows=[[0,4000,420,560,160],[3800,7400,420,560,160],[7200,10800,420,560,160],[10600,14200,420,560,160],[14000,17200,420,560,160],[17000,20100,420,560,160],[7500,7500,455,520,320],[19000,19000,455,520,320],[20000,20000,455,520,320]];
let args=process.argv.slice(2);if(process.argv[1]&&/^\d+$/.test(process.argv[1]))args=process.argv.slice(1);
for(const id of args.length?args.map(Number):rows.map((_,i)=>i+1)){[L,R,AL,AR,N]=rows[id-1];Delta=[Math.max(0,rat(L,100000)[0]),rat(R,100000)[1]];const v=test();if(!(v[0]>0&&v[1]<0))throw Error("source bracket row "+id);console.log(JSON.stringify([id,v]));}
