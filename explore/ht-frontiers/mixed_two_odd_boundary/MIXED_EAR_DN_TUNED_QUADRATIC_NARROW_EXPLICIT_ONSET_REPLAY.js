// Fixed-point interval arithmetic with exact BigInt rounding. No imports.
const P=1n<<38n,ONE=[P,P],ZERO=[0n,0n],fl=(a,b)=>a>=0n?a/b:-((-a+b-1n)/b),ce=(a,b)=>-fl(-a,b);
const rat=(a,b=1)=>[fl(BigInt(a)*P,BigInt(b)),ce(BigInt(a)*P,BigInt(b))];
const add=(x,y)=>[x[0]+y[0],x[1]+y[1]],neg=x=>[-x[1],-x[0]],sub=(x,y)=>add(x,neg(y));
function mul(x,y){let a=[x[0]*y[0],x[0]*y[1],x[1]*y[0],x[1]*y[1]],mn=a.reduce((u,v)=>u<v?u:v),mx=a.reduce((u,v)=>u>v?u:v);return [fl(mn,P),ce(mx,P)]}
const div=(x,y)=>{if(y[0]<=0n)throw Error('den');return mul(x,[fl(P*P,y[1]),ce(P*P,y[0])])};
function isq(n){if(n<2n)return n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));while(true){const y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const sq=x=>mul(x,x),sqrt=x=>{if(x[0]<0n)throw Error('sqrt');return [isq(x[0]*P),isq(x[1]*P)+1n]},pow=(x,n)=>n===0?ONE:mul(x,pow(x,n-1));
const pi=[rat(31415926,10000000)[0],rat(31415927,10000000)[1]]; // precision separately checked by Machin below
function smallatan(z){let sum=ZERO,q=sq(z),p=z;for(let i=0;i<18;i++){let w=mul(rat(1,2*i+1),p);sum=i%2?sub(sum,w):add(sum,w);p=mul(p,q);}
return [sum[0],sum[1]+mul(p,rat(1,37))[1]]}
function atansmallhalf(y){return mul(rat(2),smallatan(div(y,add(ONE,sqrt(add(ONE,sq(y)))))))}
function Iendpoint(v){let w=sub(ONE,v),at=v[0]*2n<=P?atansmallhalf(sqrt(div(v,w))):sub(mul(rat(1,2),pi),atansmallhalf(sqrt(div(w,v))));
let root=sqrt(mul(v,w)),I2=mul(rat(1,2),add(root,at));
let I3=mul(rat(1,4),add(mul(root,w),mul(rat(3),I2)));
let I4=mul(rat(1,6),add(mul(root,sq(w)),mul(rat(5),I3)));return [I2,I3,I4]}
function V(i,j,N,up){let nn=BigInt(N),x=BigInt(i),y=BigInt(j),num=y*y*(nn-x),den=x*nn*nn+num;if(!den)return up?P:0n;return (up?ce:fl)(num*P,den)}
const dbg=x=>x.map(z=>Number(z)/Number(P));
function run(N,alo,ahi){
let ca=ZERO,cb=ZERO,d=ZERO,der=ZERO;
let aA=rat(47,100),aB=rat(51,100),a=[rat(alo,100)[0],rat(ahi,100)[1]];
let ys=Array.from({length:N},(_,j)=>{let r=[rat(j*j,N*N)[0],rat((j+1)*(j+1),N*N)[1]],w=sub(ONE,r),w4=pow(w,4);return [w,w4,mul(w4,sqrt(w))]});
let last=null;
for(let i=0;i<N;i++){
let th=[rat(i,N)[0],rat(i+1,N)[1]],u=sub(rat(1,2),th),vtheta=sub(mul(rat(5),th),rat(1,2));
let FA=pow(add(ONE,mul(aA,u)),3),FB=pow(add(ONE,mul(aB,u)),3),F=pow(add(ONE,mul(a,u)),3);
let L=sub(ONE,mul(a,vtheta)),F2=sq(add(ONE,mul(a,u)));
let cur=Array.from({length:N+1},(_,j)=>Iendpoint([V(i+1,j,N,false),V(i+1,j,N,true)]));
if(i===0)last=Array.from({length:N+1},(_,j)=>Iendpoint([P,P]));
for(let j=0;j<N;j++){
let [wr,w4,w45]=ys[j],v=[V(i+1,j,N,false),V(i,j+1,N,true)],sv=sqrt(v);
let f=add(add(mul(rat(5),th),rat(1,2)),mul(rat(1,2),sub(ONE,v)));
let cw=mul(w45,sv);
ca=add(ca,mul(mul(cw,FA),sub(ONE,mul(aA,f))));
cb=add(cb,mul(mul(cw,FB),sub(ONE,mul(aB,f))));der=add(der,mul(cw,sub(mul(mul(mul(rat(3),u),F2),sub(ONE,mul(a,f))),mul(F,f))));
let I=cur[j].map((z,k)=>[z[0],last[j+1][k][1]]);
let Q1=sub(mul(L,I[0]),mul(mul(rat(2),a),I[1])),Q2=sub(mul(L,I[1]),mul(mul(rat(3),a),I[2]));
d=add(d,mul(mul(mul(w4,F),wr),sub(mul(mul(rat(13,25),wr),Q2),mul(rat(21,25),Q1))));
}
last=cur;
}
return [ca,cb,d,der].map(x=>mul(x,rat(1,N*N)));
}
const mach=sub(mul(rat(16),smallatan(rat(1,5))),mul(rat(4),smallatan(rat(1,239))));
if(mach[0]<pi[0]||mach[1]>pi[1])throw Error('pi');
let N=256;for(let lo=47;lo<51;lo++){let [ca,cb,D,der]=run(N,lo,lo+1);console.log(lo,dbg(ca),dbg(cb),dbg(D),dbg(der));if(ca[0]<=rat(186,100000)[1]||cb[1]>=rat(-195,100000)[0]||D[1]>=rat(-367,100000)[0]||der[1]>=rat(-1,10)[0])throw Error('insufficient strict interval');}
