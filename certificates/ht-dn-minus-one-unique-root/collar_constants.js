
const K=1000000000n, zz=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}

let gh=0n;for(let j=0;j<512;j++){let t=r(j,256),t2=lo(t,t);gh+=exp(lo(t2,t2))[1];}
let Ghi=(4n*gh+255n)/256n+125n;
if(100n*Ghi>=364n*K)throw Error("quarter gamma upper");
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a;
const Q=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let k=gcd(n,d);return [n/k,d/k]};
const add=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), sub=(a,b)=>add(a,[-b[0],b[1]]);
const mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]);
const pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n));
const lt=(a,b)=>a[0]*b[1]<b[0]*a[1], one=Q(1),z=Q(0);
function ck(l,h,msg){if(!lt(l,h))throw Error(msg);}
function baseLog(x){let t=div(sub(x,one),add(x,one)),a=z;for(let k=0;k<12;k++)a=add(a,div(mul(Q(2),pow(t,2*k+1)),Q(2*k+1)));
 return [a,add(a,div(mul(Q(2),pow(t,25)),mul(Q(25),sub(one,pow(t,2)))))];}
function lg(x){let n=0;while(!lt(x,Q(2))){x=div(x,Q(2));n++;}let [l,h]=baseLog(x),[L,H]=baseLog(Q(2));return [add(l,mul(Q(n),L)),add(h,mul(Q(n),H))];}
const cmp=(an,ad,bn,bd,msg)=>ck(Q(an,ad),Q(bn,bd),msg);
ck(mul(Q(16),pow(Q(364,100),6)),mul(Q(1225),pow(Q(314,100),3)),"sharp fair rate coefficient");
cmp(1000000,1,27n**16n,10n**16n,"gamma far exp");
ck(div(Q(1,512),pow(Q(2103,10000),4)),one,"eight inverse power");
ck(add(mul(Q(4,3),Q(2103,10000)),Q(1625,8000)),Q(484,1000),"eight integrated rate error");
ck(add(Q(2103,10000),Q(1625,8000)),Q(451,1000),"positive actual selected shape lower");
ck(Q(719,1000),Q(1),"scalar domain");
function scalar(s, W, A0, R, x0, exp0, tailBudget, pm, gauss, logL, gaussianLog) {
 let alpha=div(pow(s,2),W), bth=div(div(A0,R),alpha);
 ck(x0,bth,"actual passive threshold");
 ck(Q(4,10),mul(Q(367,1000),lg(Q(3))[0]),"E1 lower");
 ck(div(one, add(add(add(one,Q(331,1000)),div(pow(Q(331,1000),2),Q(2))),add(div(pow(Q(331,1000),3),Q(6)),div(pow(Q(331,1000),4),Q(24))))),exp0,"exp tail upper");
 let plus=mul(tailBudget,sub(mul(R,exp0),mul(A0,Q(4,10))));
 let p=mul(add(Q(495,1000),mul(Q(53,100),s)),mul(div(Q(991,1000),W),add(div(one,W),div(s,mul(mul(Q(2),W),add(one,W))))));
 ck(p,pm,"minus derivative cap");
 let g=mul(div(s,W),add(mul(Q(14),mul(Q(1394,1000),Q(991,1000))),mul(Q(3),add(mul(Q(186,100),Q(991,1000)),mul(Q(1513,1000),add(mul(Q(452,1000),add(mul(Q(2),gaussianLog),one)),Q(12,10)))))));
 ck(g,gauss,"Gaussian derivative cap");
 ck(lg(div(one,s))[1],gaussianLog,"Gaussian log");
 return add(add(pm,gauss),plus);
}
let s=Q(3,1000),w=Q(997,1000),l=lg(div(w,mul(Q(128),pow(s,2))))[0];
ck(Q(676,100),l,".997 core log");
let core=mul(Q(76,100),sub(mul(Q(451,1000),sub(mul(Q(998,1000),Q(676,100)),Q(1001,1000))),Q(35,100)));
let total=scalar(s,w,Q(998,1000),Q(3004,1000),Q(36000),Q(719,1000),Q(432,1000),Q(5,10),Q(192,1000),Q(676,100),Q(581,100));
ck(add(total,Q(24,100)),core,".997 strict derivative");
s=Q(6,1000);w=Q(994,1000);
ck(Q(676,100),lg(div(w,mul(Q(32),pow(s,2))))[0],".994 core log");
let tl=div(mul(Q(8),pow(s,2)),w);
ck(Q(937,10000),mul(Q(3,2),sub(Q(1,16),pow(tl,2))),"retained positive quadratic");
let coeff=sub(add(mul(Q(9969,10000),Q(676,100)),Q(937,10000)),Q(100175,100000));
core=sub(mul(Q(855,1000),sub(mul(Q(451,1000),coeff),Q(484,1000))),mul(Q(514,1000),Q(373,1000)));
total=scalar(s,w,Q(9969,10000),Q(3007,1000),Q(9100),Q(719,1000),Q(433,1000),Q(501,1000),Q(324,1000),Q(676,100),Q(512,100));
ck(add(total,Q(5,100)),core,".994 strict derivative");
console.log("Gamma quarter, .997 and .994 directional constants PASS",String(Ghi));

let EL=0n;for(let i=359;i<8192;i++){let x=(BigInt(i+1)*K+1023n)/1024n;EL+=dl(exp(x)[0],x);}
EL/=1024n;
if(EL<=790000000n)throw Error("E1 lower");
function exBounds(a){let l=a[0]*K/a[1],h=(a[0]*K+a[1]-1n)/a[1];return [exp(h)[0],exp(l)[1]]}
let Ed=[Q(35,100),Q(1,2),Q(3,4),Q(1),Q(3,2),Q(2),Q(3),Q(4),Q(6),Q(8),Q(16)], E=z;
for(let i=0;i+1<Ed.length;i++)E=add(E,mul(div(Q(2),add(Q(2),Ed[i])),Q(exBounds(Ed[i])[1]-exBounds(Ed[i+1])[0],K)));
E=add(E,mul(Q(1,9),Q(exBounds(Q(16))[1],K)));
const A=Q(9959,10000),R0=Q(2009,1000),a0=Q(348,1000),a1=Q(35,100);
ck(add(mul(R0,a0),div(mul(Q(2),a0),add(Q(2),a0))),A,".992 earlier plus sign");
ck(mul(sub(a1,a0),sub(add(R0,div(Q(2),add(Q(2),a0))),div(A,a1))),Q(4,100000),".992 transition slice");
let Tu=mul(Q(433,1000),add(Q(4,100000),sub(add(mul(R0,Q(exBounds(a1)[1],K)),E),mul(A,Q(EL,K)))));
ck(Tu,Q(481,1000),".992 tail");
const ss=Q(8,1000),www=Q(992,1000);
const coreLog=lg(div(www,mul(Q(40),pow(ss,2))))[0];ck(Q(5959,1000),coreLog,".992 core log");
let Clow=sub(mul(Q(861,1000),sub(mul(Q(451,1000),add(sub(mul(A,Q(5959,1000)),Q(100225,100000)),Q(937,10000))),Q(400,1000))),mul(Q(518,1000),Q(327,1000)));
ck(Q(1437,1000),Clow,".992 core");
let GA=mul(div(ss,www),add(mul(Q(14),mul(Q(1394,1000),Q(991,1000))),mul(Q(3),add(mul(Q(186,100),Q(991,1000)),mul(Q(1513,1000),add(mul(Q(452,1000),Q(1066,100)),Q(12,10)))))));
ck(lg(div(one,ss))[1],Q(483,100),".992 s log");ck(GA,Q(422,1000),".992 Gaussian");
let PM=mul(add(Q(495,1000),mul(Q(53,100),ss)),mul(div(Q(991,1000),www),add(div(one,www),div(ss,mul(mul(Q(2),www),add(one,www))))));
ck(PM,Q(504,1000),".992 reflected minus");
ck(add(Q(3,100),add(add(Q(481,1000),Q(422,1000)),Q(504,1000))),Clow,".992 signed total");
console.log(".992 directional constants PASS",String(EL));
