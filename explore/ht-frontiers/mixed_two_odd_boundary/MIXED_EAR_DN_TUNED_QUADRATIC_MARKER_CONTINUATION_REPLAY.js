// Portable directed interval certificate for finite tanh marker-scale continuation.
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
let L,R,AL,AR,N,kn,kd,cut,Delta,invDelta;
function test(N,alo,ahi){const ranges=[];if(cut)ranges.push([rat(alo,100)[0],rat(cut,100)[1]],[rat(cut,100)[0],rat(ahi,100)[1]]);else for(let a=alo;a<ahi;a+=10)ranges.push([rat(a,100)[0],rat(Math.min(a+10,ahi),100)[1]]);const dsum=ranges.map(x=>ZERO),qsum=ranges.map(x=>ZERO);
let ap=rat(AL,100),am=rat(AR,100),a=[rat(alo,100)[0],rat(ahi,100)[1]],C0=ZERO,C1=ZERO,D=ZERO,DER=ZERO,COMB=ZERO;
const y=Array.from({length:N},(_,j)=>{let r=clip([rat(j*j,N*N)[0],rat((j+1)*(j+1),N*N)[1]]),w=sub(ONE,r),w4=pow(w,4);return [w,mul(w4,w),mul(w4,sqrt(w)),w4]});
const z=Array.from({length:N},(_,j)=>{let S=clip([rat(j,N)[0],rat(j+1,N)[1]]),m=sub(ONE,S),d=[0,0];
// d=(1-S)^2+S^2, exact quadratic range by endpoints and vertex.
let dl=(N-j)**2+j*j,dh=(N-j-1)**2+(j+1)**2;d[0]=(2*j<=N&&2*(j+1)>=N)?P/2:rat(Math.min(dl,dh),N*N)[0];d[1]=rat(Math.max(dl,dh),N*N)[1];
let tg=clip(div(sq(m),d)),d0=div(ONE,d),c0=div(m,mul(d,sqrt(d))),u=div([S[0],S[0]],[m[1],m[1]])[0],v=m[0]<=0?null:div([S[1],S[1]],[m[0],m[0]])[1];
return [tg,sq(tg),pow(tg,3),d0,c0,u,v];
});
const kappa=rat(kn,kd),CC=Array.from({length:N},(_,j)=>Array.from({length:N},(_,l)=>{let w=y[j][0],t1=z[l][0],zt=mul(w,t1),sz=sqrt(zt),nc=sub(kappa,mul(sz,sub(rat(21,25),mul(rat(13,25),zt)))),pc=sub(mul(sz,sub(rat(84,25),mul(rat(78,25),zt))),mul(rat(3),kappa));return [nc,pc,mul(y[j][2],z[l][4])]}));
for(let i=0;i<N;i++){
let T=[rat(i,N)[0],rat(i+1,N)[1]],m=sub(ONE,T),U=sub(rat(1,2),T),AM=tanh(div([m[0],m[0]],[Delta[0],Delta[0]])),AP=tanh(div([m[1],m[1]],[Delta[1],Delta[1]])),tlo=i*(N-i),thi=(i+1)*(N-i-1);
let thes=[rat(Math.min(tlo,thi),N*N)[0],(2*i<=N&&2*(i+1)>=N)?P/4:rat(Math.max(tlo,thi),N*N)[1]],c0=sqrt(thes);
let FP=add(ONE,mul(ap,U)),FM=add(ONE,mul(am,U)),fp4=pow(FP,4),fm4=pow(FM,4),fpC=mul(mul(rat(3),ap),pow(FP,3)),fmC=mul(mul(rat(3),am),pow(FM,3));
let Ftab=ranges.map(a=>{let F=add(ONE,mul(a,U)),f3=pow(F,3),f4p=mul(rat(4),mul(U,f3)),f3p=mul(rat(3),pow(F,2)),FCp=mul(rat(3),add(f3,mul(mul(a,U),f3p)));return [a,F,f3,f4p,FCp]});
for(let j=0;j<N;j++){
let [w,w5,w45,w4]=y[j],c=[Math.max(0,dn(c0[0]*N/(j+1))),j===0?null:up(c0[1]*N/j)];
for(let l=0;l<N;l++){
let [t1,t2,t3,base,cbase,u,v]=z[l],b=[Math.max(0,dn(c[0]*u)),v===null||c[1]===null?null:up(c[1]*v)];
let bMax=sq(tanh([0,b[1]===null?null:up(b[1]/Delta[0])]))[1],bMin=sq(tanh([Math.max(0,dn(b[0]/Delta[1])),null]))[0];
let h=[dn(Delta[0]*hAt(AM[0],Math.min(1,bMax))[0]),up(Delta[1]*hAt(AP[1],Math.max(0,bMin))[1])];
let sp=sech2([dn(dn(m[0]+b[0])/Delta[1]),b[1]===null?null:up(up(m[1]+b[1])/Delta[0])]);
let dd=absRange([dn(b[0]-m[1]),b[1]===null?null:up(b[1]-m[0])]);let sm=sech2([Math.max(0,dn(dd[0]/Delta[1])),dd[1]===null?null:up(dd[1]/Delta[0])]);
let H=mul(rat(1,2),add(sp,sm));
let [nc,pc,cuspW]=CC[j][l],h1=mul(t1,h),ch=mul(cuspW,H),cf=mul(cuspW,h1);
C0=add(C0,sub(mul(fp4,ch),mul(fpC,cf)));
C1=add(C1,sub(mul(fm4,ch),mul(fmC,cf)));
let HP=mul(H,nc),hP=mul(h1,pc);
for(let k=0;k<Ftab.length;k++){let [a,F,f3,f4p,FCp]=Ftab[k];dsum[k]=add(dsum[k],sub(mul(f4p,ch),mul(FCp,cf)));qsum[k]=add(qsum[k],mul(f3,mul(cuspW,add(mul(F,HP),mul(a,hP)))));}
}
}}
return [C0,C1,[0,0],[Math.min(...dsum.map(x=>x[0])),Math.max(...dsum.map(x=>x[1]))],[Math.min(...qsum.map(x=>x[0])),Math.max(...qsum.map(x=>x[1]))]].map(x=>mul(x,rat(1,N**3)));
}
const dbg=x=>x.map(z=>Number(z)/Number(P));
const rows=[[100,115,34,68,256,7,30],[110,130,33,69,256,7,30],[125,150,34,69,256,7,30],[145,180,34,69,224,7,30],[175,200,34,66,192,7,30],[195,235,35,69,224,7,30],[230,275,36,69,224,7,30],[270,310,33,71,192,1,6],[300,350,36,67,192,1,6,51],[340,400,33,73,192,1,6],[390,445,35,72,192,1,6],[435,490,36,74,192,1,6],[480,530,38,69,192,1,6,53],[520,600,36,74,192,1,6],[590,690,37,80,192,1,6],[680,740,42,72,192,1,6,57],[730,820,41,77,192,1,6],[810,915,41,79,192,1,6],[900,970,45,75,192,1,6,60],[960,1040,47,74,192,1,6,60],[1030,1120,48,76,192,1,6,62],[1100,1200,50,78,192,1,6,64],[1190,1280,47,80,192,1,6],[1250,1450,49,80,192,1,6,64],[1440,1670,47,84,192,1,6],[1650,1850,48,85,192,1,6],[1830,2040,49,87,192,1,6],[2000,2250,55,82,192,1,6,68],[2240,2600,49,90,192,1,6],[2580,3000,51,94,192,1,6],[2980,3450,50,96,192,1,6],[3420,3950,54,97,192,1,6],[3900,4500,60,89,192,1,6,74],[4480,5200,56,100,192,1,6],[5170,6100,56,102,192,1,6],[6070,7000,58,102,192,1,6],[6970,7860,59,104,192,1,6],[7800,9100,65,94,192,1,6,79],[9080,10000,63,105,192,1,6]];
if(rows[0][0]!==100||rows.at(-1)[1]!==10000)throw Error("scale endpoints");
for(let k=1;k<rows.length;k++){const p=rows[k-1],c=rows[k];if(c[0]>p[1]||c[2]>=p[3]||p[2]>=c[3]||c[0]<=p[0]||c[1]<=p[1])throw Error("cover/overlap");}
let args=process.argv.slice(2);if(process.argv[1]&&/^\d+$/.test(process.argv[1]))args=process.argv.slice(1);
let run=args.length?args.map(Number):rows.map((_,i)=>i+1);
for(const id of run){[L,R,AL,AR,N,kn,kd,cut]=rows[id-1];Delta=[rat(L,1000)[0],rat(R,1000)[1]];invDelta=div(ONE,Delta);
const v=test(N,AL,AR);
if(!(v[0][0]>rat(1,4000)[1]&&v[1][1]<rat(-1,15000)[0]&&v[3][1]<rat(-3,100)[0]&&v[4][1]<rat(-1,20000)[0]))throw Error("interval guard at row "+id+" "+JSON.stringify(v));
console.log(JSON.stringify([id,rows[id-1],v[0][0],v[1][1],v[3][1],v[4][1]]));
}
