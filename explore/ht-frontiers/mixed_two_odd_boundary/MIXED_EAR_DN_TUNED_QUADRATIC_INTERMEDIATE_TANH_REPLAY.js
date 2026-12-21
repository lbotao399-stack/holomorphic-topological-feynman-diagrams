// Portable directed interval certificate for 0.99 <= B/x <= 1.01.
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
const STEP=1024, MAX=12*STEP, TAB=[ZERO];
(function table(){let q=rat(1,STEP/2),s=ONE,p=ONE;
for(let i=1;i<=9;i++){p=mul(p,mul(q,rat(1,i)));s=i%2?sub(s,p):add(s,p);}
s=[s[0],up(s[1]+mul(p,mul(q,rat(1,10)))[1])];
let e=ONE;
for(let i=1;i<=MAX;i++){e=clip(mul(e,s));TAB.push(clip(div(sub(ONE,e),add(ONE,e))));}
})();
function tanh(x){let a=x[0]>=Number(MAX)*P/Number(STEP)?MAX:Math.max(0,Math.floor(dn(x[0]*STEP)));let b=x[1]===null?MAX+1:Math.ceil(up(x[1]*STEP));return [TAB[a][0],b>MAX?P:TAB[b][1]]}
function sech2(x){let z=tanh(x);return clip(sub(ONE,sq(z)))}
function absRange(x){return [x[0] <= 0 && (x[1]===null||x[1]>=0)?0:x[0]>0?x[0]:-x[1],x[1]===null?null:max(-x[0],x[1])]}
function hAt(a,z){if(a===0||z===P)return ZERO;let A=[a,a],Z=[z,z];return div(mul(A,sub(ONE,Z)),sub(ONE,mul(sq(A),Z)))}
const Delta=[rat(99,100)[0],rat(101,100)[1]],invDelta=div(ONE,Delta);
function test(N,alo,ahi){
let ap=rat(50,100),am=rat(68,100),a=[rat(alo,100)[0],rat(ahi,100)[1]],C0=ZERO,C1=ZERO,D=ZERO,DER=ZERO;
const y=Array.from({length:N},(_,j)=>{let r=clip([rat(j*j,N*N)[0],rat((j+1)*(j+1),N*N)[1]]),w=sub(ONE,r),w4=pow(w,4);return [w,mul(w4,w),mul(w4,sqrt(w)),w4]});
const z=Array.from({length:N},(_,j)=>{let S=clip([rat(j,N)[0],rat(j+1,N)[1]]),m=sub(ONE,S),d=[0,0];
// d=(1-S)^2+S^2, exact quadratic range by endpoints and vertex.
let dl=(N-j)**2+j*j,dh=(N-j-1)**2+(j+1)**2;d[0]=(2*j<=N&&2*(j+1)>=N)?P/2:rat(Math.min(dl,dh),N*N)[0];d[1]=rat(Math.max(dl,dh),N*N)[1];
let tg=clip(div(sq(m),d)),d0=div(ONE,d),c0=div(m,mul(d,sqrt(d))),u=div([S[0],S[0]],[m[1],m[1]])[0],v=m[0]<=0?null:div([S[1],S[1]],[m[0],m[0]])[1];
return [tg,sq(tg),pow(tg,3),d0,c0,u,v];
});
for(let i=0;i<N;i++){
let T=[rat(i,N)[0],rat(i+1,N)[1]],m=mul(sub(ONE,T),invDelta),U=sub(rat(1,2),T),A=tanh(m),tlo=i*(N-i),thi=(i+1)*(N-i-1);
let thes=[rat(Math.min(tlo,thi),N*N)[0],(2*i<=N&&2*(i+1)>=N)?P/4:rat(Math.max(tlo,thi),N*N)[1]],c0=mul(sqrt(thes),invDelta);
let F=add(ONE,mul(a,U)),FP=add(ONE,mul(ap,U)),FM=add(ONE,mul(am,U)),f4=pow(F,4),f3=pow(F,3),fp4=pow(FP,4),fm4=pow(FM,4),fpC=mul(mul(rat(3),ap),pow(FP,3)),fmC=mul(mul(rat(3),am),pow(FM,3)),FC=mul(mul(rat(2),a),f3);
let f4p=mul(rat(4),mul(U,f3)),f3p=mul(rat(3),pow(F,2)),FCp=mul(rat(3),add(f3,mul(mul(a,U),f3p)));
for(let j=0;j<N;j++){
let [w,w5,w45,w4]=y[j],c=[Math.max(0,dn(c0[0]*N/(j+1))),j===0?null:up(c0[1]*N/j)];
for(let l=0;l<N;l++){
let [t1,t2,t3,base,cbase,u,v]=z[l],b=[Math.max(0,dn(c[0]*u)),v===null||c[1]===null?null:up(c[1]*v)];
let B=sq(tanh(b)),h=mul(Delta,[hAt(A[0],Math.min(1,B[1]))[0],hAt(A[1],Math.max(0,B[0]))[1]]),sp=sech2([dn(m[0]+b[0]),b[1]===null?null:up(m[1]+b[1])]);
let sm=sech2(absRange([dn(b[0]-m[1]),b[1]===null?null:up(b[1]-m[0])]));
let H=mul(rat(1,2),add(sp,sm));
let cuspW=mul(w45,cbase),h1=mul(t1,h),ch=mul(cuspW,H),cf=mul(cuspW,h1);
C0=add(C0,sub(mul(fp4,ch),mul(fpC,cf)));
C1=add(C1,sub(mul(fm4,ch),mul(fmC,cf)));
DER=add(DER,sub(mul(f4p,ch),mul(FCp,cf)));
let zt=mul(w,t1), negcoef=sub(rat(21,25),mul(rat(13,25),zt)), poscoef=sub(rat(84,25),mul(rat(78,25),zt));
let pol=sub(mul(mul(a,h1),poscoef),mul(mul(F,H),negcoef));
D=add(D,mul(mul(mul(w5,base),mul(f3,t1)),pol));
}
}}
return [C0,C1,D,DER].map(x=>mul(x,rat(1,N**3)));
}
const dbg=x=>x.map(z=>Number(z)/Number(P));
const mode=process.argv.includes('global')?'global':process.argv.includes('sign')?'sign':'all';
if(mode!=='global'){for(let a=50;a<68;a+=6){let u=test(256,a,a+6);console.log('sign',a,u.map(dbg));if(u[0][0]<=rat(8,1000)[1]||u[1][1]>=rat(-6,1000)[0]||u[2][1]>=rat(-5,1000)[0])throw Error('sign guard');}}
if(mode!=='sign'){for(let a=0;a<200;a+=20){let u=test(96,a,a+20);console.log('monotone',a,dbg(u[3]));if(u[3][1]>=rat(-12,100)[0])throw Error('derivative guard');}}
