const ONE=[1,1],ZERO=[0,0],E=2**-48;
function dn(x){return x-E*(Math.abs(x)+1)}function up(x){return x+E*(Math.abs(x)+1)}
const rat=(a,b=1)=>[dn(a/b),up(a/b)],ia=(a,b)=>[dn(a[0]+b[0]),up(a[1]+b[1])],neg=a=>[-a[1],-a[0]],sub=(a,b)=>ia(a,neg(b));
function im(x,y){let a=x[0]*y[0],b=x[0]*y[1],c=x[1]*y[0],d=x[1]*y[1];return [dn(Math.min(a,b,c,d)),up(Math.max(a,b,c,d))]}
const div=(x,y)=>{if(y[0]<=0)throw Error('den');return im(x,[dn(1/y[1]),up(1/y[0])])};
const bits=new DataView(new ArrayBuffer(8));
function dy(x){bits.setFloat64(0,x);const b=bits.getBigUint64(0),ex=Number((b>>52n)&2047n),ma=b&((1n<<52n)-1n);return [ex===0?ma:ma+(1n<<52n),ex===0?-1074:ex-1075]}
function leSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))<=b:a*a<=(b<<BigInt(-s))}
function geSquare(x,y){const [a,p]=dy(x),[b,q]=dy(y),s=2*p-q;return s>=0?(a*a<<BigInt(s))>=b:a*a>=(b<<BigInt(-s))}
const sqrt=x=>{let a=Math.max(0,x[0]),b=Math.max(0,x[1]),l=Math.max(0,dn(Math.sqrt(a))),h=up(Math.sqrt(b));if(!leSquare(l,a)||!geSquare(h,b))throw Error('sqrt enclosure');return [l,h]};
const sq=x=>im(x,x),pow=(x,n)=>n===0?ONE:im(x,pow(x,n-1));
const min=Math.min,max=Math.max,clip=x=>[Math.max(x[0],0),Math.min(x[1],1)];

const sqr=x=>{let a=x[0],b=x[1];return [a<=0&&b>=0?0:Math.max(0,dn(Math.min(a*a,b*b))),up(Math.max(a*a,b*b))]};
function fsqrt(a,b){let A=Math.max(0,a),B=Math.max(0,b),l=Math.max(0,dn(Math.sqrt(A))),h=up(Math.sqrt(B));if(l&&!(l*l>2**-900&&l*l*(1+2**-47)<=A)&&!leSquare(l,A))throw Error('sqrt lower');if(!(h*h>2**-900&&h*h*(1-2**-47)>=B)&&!geSquare(h,B))throw Error('sqrt upper');return [l,h]}
const pi=[rat(157,50)[0],rat(22,7)[1]],STEP=256,EMAX=16384,ET=[ONE];
let e=ONE,ep=ONE,qStep=rat(1,STEP),z0=ONE;
for(let i=1;i<=9;i++){ep=im(ep,im(qStep,rat(1,i)));z0=i%2?sub(z0,ep):ia(z0,ep);}
z0=[z0[0],up(z0[1]+im(ep,im(qStep,rat(1,10)))[1])];
for(let i=1;i<=EMAX;i++){e=clip(im(e,z0));ET.push(e)}
function expneg(z){let i=Math.max(0,Math.min(EMAX,Math.floor(dn(z[0]*STEP)))),j=Math.max(0,Math.ceil(up(z[1]*STEP)));return [j>EMAX?0:ET[j][0],ET[i][1]];}


const Delta=ONE, amin=rat(1,2),amax=rat(17,25),ar=[amin[0],amax[1]];
const Cnorm=div(ONE,sqrt(pi));

const TT=ET.map(e=>clip(div(sub(ONE,e),ia(ONE,e))));
function tanh(u){
 let a=Math.max(0,Math.min(EMAX,Math.floor(dn(u[0]*2*STEP))));
 let b=Math.max(0,Math.ceil(up(u[1]*2*STEP)));
 return [TT[a][0],b>EMAX?1:TT[b][1]];
}
function rangeabs(x){return x[0]<=0&&x[1]>=0?[0,Math.max(-x[0],x[1])]:[Math.min(Math.abs(x[0]),Math.abs(x[1])),Math.max(Math.abs(x[0]),Math.abs(x[1]))]}
function HH(u){let [a,b]=tanh(rangeabs(u));return [Math.max(0,dn(1-b*b)),Math.min(1,up(1-a*a))];}
function hAt(a,z){if(a===0||z===1)return ZERO;const q=a*(1-z)/(1-a*a*z);return [Math.max(0,q-2**-43),Math.min(1,q+2**-43)];}
const N=448,C=[ZERO,ZERO],AA=[rat(57,100),rat(62,100)];
const ys=Array.from({length:N},(_,i)=>{const y=clip([rat(i,N)[0],rat(i+1,N)[1]]),d=clip(sub(ONE,sqr(y)));return [y,im(pow(d,4),sqrt(d))];});
const ss=Array.from({length:N},(_,i)=>{const z=clip([rat(i,N)[0],rat(i+1,N)[1]]),q=clip(sub(ONE,sqr(z))),d=sqrt(q);return [[div([z[0],z[0]],[d[1],d[1]])[0],d[0]>0?div([z[1],z[1]],[d[0],d[0]])[1]:null],q];});
function etanh(x){if(x[1]===null)return [tanh([x[0],x[0]])[0],1];return tanh(x);}
function eh(x){if(x[1]===null){let z=Math.max(0,x[0]);return [0,HH([z,z])[1]];}return HH(x);}
for(let i=0;i<N;i++){
 const th=clip([rat(i,N)[0],rat(i+1,N)[1]]),m=clip(sub(ONE,th)),A=tanh(m),c=sqrt(im(th,m)),q=sub(rat(1,2),th),F=AA.map(a=>ia(ONE,im(a,q)));
 const D=F.map(f=>pow(f,4)),R=F.map((f,j)=>im(rat(3),im(AA[j],pow(f,3))));
 for(const [y,weight] of ys){
  const l=div([c[0],c[0]],[y[1],y[1]])[0],h=y[0]>0?div([c[1],c[1]],[y[0],y[0]])[1]:null;
  for(const [S,u] of ss){
   const b=[Math.max(0,dn(l*S[0])),h===null||S[1]===null?null:up(h*S[1])],Z=sqr(etanh(b));
   const hpair=[hAt(A[0],Math.min(1,Z[1]))[0],hAt(A[1],Math.max(0,Z[0]))[1]];
   const mp=[dn(m[0]+b[0]),b[1]===null?null:up(m[1]+b[1])],mn=[dn(b[0]-m[1]),b[1]===null?null:up(b[1]-m[0])];
   
   const [hl,hh]=eh(mp),[kl,kh]=eh(mn);
   const H0=Math.max(0,dn((hl+kl)/2)),H1=Math.min(1,up((hh+kh)/2)),K0=Math.max(0,dn(u[0]*hpair[0])),K1=up(u[1]*hpair[1]);
   for(let k=0;k<2;k++){
     const lo=D[k][0]*H0-R[k][1]*K1-2**-43,hi=D[k][1]*H1-R[k][0]*K0+2**-43;
     const pl=lo*(lo<0?weight[1]:weight[0]),ph=hi*(hi<0?weight[0]:weight[1]);
     C[k]=ia(C[k],[dn(pl),up(ph)]);
   }
  }
 }
}
const out=C.map(x=>im(rat(1,N**3),x));if(out[0][0]<=0||out[1][1]>=0)throw Error('tuner bracket guard: '+JSON.stringify(out));console.log(JSON.stringify(out));
