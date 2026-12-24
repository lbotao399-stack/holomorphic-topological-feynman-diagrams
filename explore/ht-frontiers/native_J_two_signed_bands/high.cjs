// Exact high-range Poisson band weights; bounded arithmetic-only pilot.
// No angle/radial physics, no compact J inference.
"use strict";
const S=1n<<384n, LAM_MAX=162n;
const min=(a,b)=>a<b?a:b, max=(a,b)=>a>b?a:b;
function insist(test,msg){if(!test)throw Error(msg);}
function ceil(n,d){insist(n>=0n&&d>0n,"ceil domain");return(n+d-1n)/d;}
function rationalCheck(p,d){
 insist(p>=0n&&d>0n&&p<=LAM_MAX*d,"argument outside [0,162]");
}
function outwardSquare(l,u,k){
 insist(0n<=l&&l<=u&&u<=S,"square seed");
 for(let i=0;i<k;i++){l=l*l/S;u=min(S,ceil(u*u,S));}
 return [l,u];
}
function expNegative(p,d){
 rationalCheck(p,d);
 const D0=512n*d;
 let an=1n,dn=1n,pow=1n, lower;
 for(let n=1;n<=80;n++){
  pow*=-p;
  an=BigInt(n)*D0*an+pow;
  dn*=BigInt(n)*D0;
  if(n===79)lower=an*S/dn;
 }
 const ans=outwardSquare(lower,ceil(an*S,dn),9);
 insist(ans[1]-ans[0]<1n<<12n,"wide exp interval");
 if(p!==0n)insist(ans[0]>0n,"zero low exp");
 return ans;
}
// Independent positive-series reciprocal at a different reduction radius.
function expNegativeIndependent(p,d){
 rationalCheck(p,d);
 const D0=64n*d;
 let an=1n,dn=1n,pow=1n;
 for(let n=1;n<=128;n++){
  pow*=p;an=BigInt(n)*D0*an+pow;dn*=BigInt(n)*D0;
 }
 const td=dn*129n*D0*(130n*D0-p);
 const tn=pow*p*130n*D0;
 const upperNum=an*(td/dn)+tn; // td is exactly divisible by dn
 return outwardSquare(S*td/upperNum,ceil(S*dn,an),6);
}
// Q_n(x)=exp(-x) sum_{k=0}^n x^k/k!, in increasing n.
function survivals(p,d,nmax=258){
 const [el,eu]=expNegative(p,d);
 let an=1n,dn=1n,pow=1n, out=[];
 for(let n=0;n<=nmax;n++){
  if(n){pow*=p;an=BigInt(n)*d*an+pow;dn*=BigInt(n)*d;}
  let l=el*an/dn,u=min(S,ceil(eu*an,dn));
  insist(l<=u && u-l<1n<<256n,"wide or crossed survival interval n="+n);
  if(n)insist(out[n-1][0]<=u,"survival n-monotonicity");
  out.push([l,u]);
 }
 return out;
}
function survivalIndependent(p,d,n,eI){
 let fac=1n;for(let k=1;k<=n;k++)fac*=BigInt(k);
 let invFactNumerator=fac, num=0n;
 for(let k=0;k<=n;k++){
  num+=invFactNumerator*p**BigInt(k)*d**BigInt(n-k);
  if(k<n)invFactNumerator/=BigInt(k+1);
 }
 let den=fac*d**BigInt(n);
 return [eI[0]*num/den,min(S,ceil(eI[1]*num,den))];
}
function overlap(a,b){return max(a[0],b[0])<=min(a[1],b[1]);}
// Endpoint arguments are x=2b; db=dx/2. Q_n decreases in x.
function bandMass(A,B,n){
 insist(A[n][1]>=B[n][0],"survival x-monotonicity");
 let l=max(0n,A[n][0]-B[n][1])/2n,u=ceil(A[n][1]-B[n][0],2n);
 insist(l<=u&&u-l<1n<<257n,"wide or crossed band mass");
 return [l,u];
}
function out18(a){
 const d=10n**18n;return [String(a[0]*d/S),String(ceil(a[1]*d,S))];
}


const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);

const K=1000000000n, zz=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}

const NS=128,piL=3141590000n,piH=3141600000n;
function exL(x){return x>=24n*K?0n:exp(x)[0]}
function exU(x){return x>=24n*K?1n:exp(x)[1]}
function dL(x){return o-exU(x)} function dU(x){return o-exL(x)}
let dcache=new Map;
function dig(ids){
 if(!ids)return [0n,0n,0n,0n];
 if(dcache.has(ids))return dcache.get(ids);
 let xl=BigInt(ids)*K/4096n,xu=(BigInt(ids)*K+4095n)/4096n;
 let A=0n,B=0n,C=0n,D=0n;
 for(let i=0;i<NS;i++){
  let a=r(i,NS),b=r(i+1,NS),aL=lo(a,a),aH=hi(a,a),bL=lo(b,b),bH=hi(b,b);
  let d0=lo(o+aL,o+aL),d1=hi(o+bH,o+bH);
  let l0=dL(lo(xl,aL)),h0=dU(hi(xu,bH)),l1=dL(dl(xl,bH)),h1=aL===0n?o:dU(dh(xu,aL));
  A+=lo(dl(aL,d1),l0)+lo(dl(o,d1),l1);
  B+=hi(dh(bH,d0),h0)+hi(dh(o,d0),h1);
  C+=lo(dl(aL,hi(d1,o+bH)),l0+l1);
  D+=hi(dh(bH,lo(d0,o+aL)),h0+h1);
 }
 let V=[dl(4n*A,BigInt(NS)*piH),dh(4n*B,BigInt(NS)*piL),dl(16n*C,BigInt(NS)*piH),dh(16n*D,BigInt(NS)*piL)];
 dcache.set(ids,V);return V;
}

const py="import sys,json,resource,hashlib\nfrom math import comb,factorial\nfrom functools import lru_cache\nfrom fractions import Fraction as F\nfrom pathlib import Path\nsys.dont_write_bytecode=True\nresource.setrlimit(resource.RLIMIT_AS,(320<<20,320<<20))\nresource.setrlimit(resource.RLIMIT_CPU,(20,21))\nP=Path(sys.argv[1]).resolve()\nfor name,sha in {'base.py':'97b3046e40f4c893ca056d9a7afcbc3cbb4318e26943aa4086a5e88921371f04','oldbase.py':'3ae69c2e1d3efda3c937d749d888b1c01e6e4e0ee597b1754a7f71eaf42baf13'}.items():\n assert hashlib.sha256((P/name).read_bytes()).hexdigest()==sha\nsys.path.insert(0,str(P))\nfrom base import modes_bern\nJ0,J1=52,111\nH=1<<192\nden=1024\nxs=[0]+list(range(1,33))+list(range(34,65,2))+list(range(68,129,4))+list(range(136,257,8))+list(range(272,513,16))+list(range(544,1025,32))\nassert len(xs)==113 and xs[-1]==den\nDmax=2*J1+4\nFF=[factorial(i) for i in range(Dmax+3)]\nC=[[comb(n,k) for k in range(n+1)] for n in range(Dmax+1)]\nxp=[[x**k for k in range(Dmax+1)] for x in xs]\nyp=[[(den-x)**k for k in range(Dmax+1)] for x in xs]\ntailp=[den**k for k in range(Dmax+1)]\nact=[F(1)]\nfor k in range(J1+2):act.append(act[-1]*F(2*k+1,2*k+4))\ndef ca(j):return (act[j]+act[j+1])/(1+act[1])\n@lru_cache(None)\ndef sw(p,l):\n if not l:return 1\n a=p+l+1;b=p+2*l-1\n if a>b:return p\n if a>0:return p*(FF[b]//FF[a-1])\n if b<0:return p*((-1)**(l-1))*(FF[-a]//FF[-b-1])\n return 0\ndef auth(j,I):\n cf=[12*4**(j-l)*(j-l+1)*(FF[j]//FF[l]) for l in range(j+1)]\n tf=[(FF[2*(j-l)+3]//(FF[j-l]*FF[j-l+1]))*(FF[j]//FF[l]) for l in range(j+1)]\n def vip(p):return sum(sw(p,l)*((2*p+1)*tf[l]+cf[l]) for l in range(j+1))\n vv=[vip(-i) for i in range(j+2)]\n for k,x in enumerate(I):assert sum((-1)**i*C[k][i]*vv[i] for i in range(k+1))==6*FF[j]*x\n assert vip(1)==6*FF[j]*sum(I)\ndef rational(x):return [str(x.numerator),str(x.denominator)]\ndef outward(x):\n assert x>=0\n return [str(H*x.numerator//x.denominator),str(-((-H*x.numerator)//x.denominator))]\ndef one(j):\n n=2*j+3; d=n-2; e=j+1; D=n+1\n A=[1]\n for r in range(e):\n  a,rem=divmod((3*r+e+8)*A[r]-(2*r+2*e+6)*(A[r-1] if r else 0),r+1)\n  assert not rem;A.append(a)\n def a(r):return A[r] if r>=0 else 0\n def b(r):return a(r)-2*a(r-1) if r>=0 else 0\n I=[k*(a(e-k)+b(e-k))+a(e-k-1)+2*b(e-k-1) for k in range(e+1)]\n assert min(I)>0;auth(j,I)\n Ib=I+[0]*(n+1-len(I))\n scale=F(24*FF[2*j],5*4**j*FF[n])\n pref=[0]\n for v in Ib:pref.append(pref[-1]+v)\n pref=[v*C[D][k] for k,v in enumerate(pref)]\n # All grid antiderivatives have a single denominator.\n Q=tailp[D]\n numer=[sum(pref[k]*xp[i][k]*yp[i][D-k] for k in range(D+1)) for i in range(len(xs))]\n assert numer[0]==0 and numer[-1]==Q*sum(I)\n factor=scale/F(D*Q)\n diff=[b-a for a,b in zip(numer,numer[1:])]\n assert min(diff)>0 and sum(diff)==numer[-1]\n M=F(sum(I),D)*scale\n CA=ca(j);delta=CA-M\n assert 0<M<CA<1\n if j in {52,80,111}:\n  raw=modes_bern(j)\n  assert len(raw)==d+1\n  assert all(raw[k]*F(C[d][k],C[n][k])==scale*Ib[k] for k in range(d+1))\n  p=[0]*(n+1)\n  for k,v in enumerate(I):\n   for r in range(n-k+1):p[k+r]+=v*C[n][k]*(-1)**r*C[n-k][r]\n  pp=[F(0)]+[F(v,i+1) for i,v in enumerate(p)]\n  for w in [0,1,16,32,64,128,256,512,1024]:\n   x=F(w,den);out=F(0)\n   for v in pp[::-1]:out=out*x+v\n   assert scale*out==factor*numer[xs.index(w)]\n  a0=F(0);m=F(1)\n  for k in range(2*j+1):\n   a0+=(-2)**k*C[2*j][k]*m;m*=F(2*k+3,2*k+10)\n  assert a0==CA\n out=[outward(factor*v) for v in diff]\n ml,mh=outward(M)\n assert sum(int(z[0]) for z in out)<=int(ml)<=int(mh)<=sum(int(z[1]) for z in out)\n return [j,outward(delta),out, len(I)]\nrows=[one(j) for j in range(J0,J1+1)]\nassert all(ca(j+1)<ca(j) for j in range(J1+1))\nprint(json.dumps({'rows':rows,'xs':xs,'ca32':rational(ca(32)),'ca112':rational(ca(112))},separators=(',',':')))\n";

const child=require("child_process").spawnSync("python3",["-c",py,process.argv[2]||"certificates/ht-dn-linked-native-source-fifty-six-to-sixty-four"],{
 encoding:"utf8",timeout:22000,maxBuffer:4<<20,env:{...process.env,PYTHONDONTWRITEBYTECODE:"1"}
});
if(child.error||child.status!==0)throw Error("auth fused native shape stopped: "+(child.stderr??"")+" "+(child.error??""));
const data=JSON.parse(child.stdout);
const H=1n<<192n, fq=a=>Q(a[0],a[1]), zz0=0n;
const arr=x=>x.map(BigInt);
const [loT,hiT]=[survivals(160n,1n,223),survivals(162n,1n,223)];
for(const [x,tab,indices] of [[160n,loT,[63,102,104,160]],[162n,hiT,[160,222,223]]]){
 const expI=expNegativeIndependent(x,1n);
 for(let n of indices)insist(overlap(tab[n],survivalIndependent(x,1n,n,expI)),"independent Poisson "+x+"/"+n);
}
function product(W,m){return [W[0]*m[0]/S,ceil(W[1]*m[1],S)];}
function addPair(a,b){return[a[0]+b[0],a[1]+b[1]];}
const low32=fq(data.ca32),high112=fq(data.ca112);
const omPoisson=loT[63][1]+ceil(loT[102][1]*low32[0],low32[1])+ceil((S-hiT[223][0])*high112[0],high112[1]);
insist(omPoisson*10000000n<S,"omitted mode budget");
const omitted=ceil(omPoisson*H,S);
const xs=data.xs, rows=data.rows;
insist(xs.length===113&&rows.length===60,"fused metadata");
const jLower=(()=>{
const K=1000000000n, z=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}
function h(x){let L=x,U=x,tl=x,tu=x,a=lo(x,x),b=hi(x,x);for(let j=1n;j<=10n;j++){tl=lo(tl,a)/j;tu=(hi(tu,b)+j-1n)/j;let l=tl/(2n*j+1n),u=(tu+2n*j)/(2n*j+1n);if(j%2n){L-=u;U-=l}else{L+=l;U+=u}}return [L-(hi(tu,b)+10n)/11n/23n-1n,U]}

const NS=512,NY=128,hTop=h(o)[1];
function IminusUpper(q){
 let moment=o,power=o,sum=z;
 for(let n=1n;n<=8n;n++){
  moment=(hi(moment,2n*o*n)+2n*n)/(2n*n+1n);
  power=(hi(power,q)+n-1n)/n;
  sum+=hi(power,moment);
 }
 return sum+8268n; // 3/9! < 8268/10^9
}

function IminusLower(q){
 let moment=o,power=o,sum=z;
 for(let n=1n;n<=8n;n++){
  moment=lo(moment,2n*o*n)/(2n*n+1n);
  power=lo(power,q)/n;
  sum+=lo(power,moment);
 }
 return sum;
}
const max0=x=>x>=0n?x:0n;
let bins=[];
for(let i=0;i<NS;i++){
 let sa=r(4*i,NS),sb=r(4*(i+1),NS),L=lo(sa,sa),U=hi(sb,sb), e1=exp(4n*L)[1];
 let pos=z,neg=z,D=z,G=z,P=z;
 for(let j=0;j<NY;j++){
  let a=r(j,NY),b=r(j+1,NY),a2=lo(a,a),b2=hi(b,b),b4=hi(b2,b2),a4=lo(a2,a2);
  let dL=(o-b2)/4n,dH=(o-a2+3n)/4n,Q0=dl(L,L+dH),Q1=dh(U,U+dL),q=hi(Q1,b2),q0=lo(Q0,a2);
  let rt=isq(Q0*K),rh=isq(Q1*K)+1n, H1=hi(rh,exp(q0)[1]),Hp1=hi(rh,exp(Q0)[1]);
  let bracket=2n*o-3n*a2/2n-a4/4n;
  let diff=Q1-IminusLower(q0);
  let C0=3n*a2+a4/4n,C1=3n*b2+(b4+3n)/4n;
  bracket+=diff>=0n?hi(diff,C1):-lo(-diff,C0);
  neg+=hi(H1,bracket);
  let W=2n*o+3n*a2/2n;
  pos+=lo(W,max0(h(o)[0]-h(rh)[1]));
  let F4=2n*o+3n*a2+a4/8n, UF=2n*o+3n*b2+(b4+7n)/8n, YR=dh(4n*b2+b4,F4), E0=(o-Q0+1n)/2n+hi(Q1,YR), Q12=hi(Q1,Q1);
  D+=ceD(hi(UF,Hp1+hi(e1,H1)),2n);
  G+=ceD(hi(UF,hi(Hp1,E0+Q12)+hi(hi(e1,H1),E0+hi(Q12,b2))),2n);
  let Cy=3n*a+lo(a2,a)/4n;
  P+=lo(2n*Cy,max0(h(lo(a,rt))[0]));
 }
 bins.push([L,U,flD(pos-hi(e1,neg),BigInt(NY)),ceD(D,BigInt(NY)),ceD(G,BigInt(NY)),lo(exp(4n*U)[0],P)/BigInt(NY)]);
}
function ceD(a,b){return a>=0n?(a+b-1n)/b:a/b}
function flD(a,b){return -ceD(-a,b)}
function kp(B,L,up){
 if(B===0n)return 0n;
 let v=o+(up?dl(L,B):dh(L,B)),val=up?lo(lo(v,v),lo(v,v)):hi(hi(v,v),hi(v,v));
 return up?dh(o,val):dl(o,val);
}
function inflate(z,k0,k1){return z>=0n?lo(z,k0):-hi(-z,k1)}
function jointBand(a,b){
 let A=r(a,128),B=r(b,128),G=z,C=z;
 for(let [L,U,Z,D,E,P] of bins){
  let k0=kp(A,U,false),k1=kp(B,L,true);
  G+=inflate(Z-dh(E,A+L),k0,k1);
  C+=inflate(P-dh(D,A+L),k0,k1);
 }

 let tail=0n;
 for(let [l,h] of [[4,5],[5,6],[6,8],[8,12],[12,16]])tail+=hi(kp(B,r(l*l),true),dh(r(h-l),r(l*h)));
 let end=(BigInt(b)**4n*K+128n**4n*9n*16n**9n-1n)/(128n**4n*9n*16n**9n);
 tail+=end;
 let U0=flD(4n*G,BigInt(NS))-ceD(87n*tail,100n)-1n,U1=flD(4n*C,BigInt(NS))-ceD(576n*tail,1000n);
 return [U0,U1,U0+flD(U1<0n?U1:0n,2n)];
}


return {jointBand,h1:h(o)};})();

const upperRows=(()=>{
const K=1000000000n, z=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}
function h(x){let L=x,U=x,tl=x,tu=x,a=lo(x,x),b=hi(x,x);for(let j=1n;j<=10n;j++){tl=lo(tl,a)/j;tu=(hi(tu,b)+j-1n)/j;let l=tl/(2n*j+1n),u=(tu+2n*j)/(2n*j+1n);if(j%2n){L-=u;U-=l}else{L+=l;U+=u}}return [L-(hi(tu,b)+10n)/11n/23n-1n,U]}

const NS=512,NY=128,hTop=h(o)[1];
function IminusUpper(q){
 let moment=o,power=o,sum=z;
 for(let n=1n;n<=8n;n++){
  moment=(hi(moment,2n*o*n)+2n*n)/(2n*n+1n);
  power=(hi(power,q)+n-1n)/n;
  sum+=hi(power,moment);
 }
 return sum+8268n; // 3/9! < 8268/10^9
}
let bins=[];
for(let i=0;i<NS;i++){
 let sa=r(4*i,NS),sb=r(4*(i+1),NS),L=lo(sa,sa),U=hi(sb,sb), e0=exp(4n*U)[0],e1=exp(4n*L)[1];
 let pos=z,neg=z, D=z,G=z,P=z;
 for(let j=0;j<NY;j++){
  let a=r(j,NY),b=r(j+1,NY),a2=lo(a,a),b2=hi(b,b),b4=hi(b2,b2),a4=lo(a2,a2);
  let dL=(o-b2)/4n,dH=(o-a2+3n)/4n,Q0=dl(L,L+dH),Q1=dh(U,U+dL), q=hi(Q1,b2),q0=lo(Q0,a2);
  let rt=isq(Q0*K),rh=isq(Q1*K)+1n, H0=lo(rt,exp(q)[0]),Hp0=lo(rt,exp(Q1)[0]);
  let bracket=2n*o-(3n*b2+1n)/2n-(b4+3n)/4n;
  let diff=Q0-IminusUpper(q);
  let C0=3n*a2+a4/4n,C1=3n*b2+(b4+3n)/4n;
  bracket+=diff>=0n?lo(diff,C0):-hi(-diff,C1);
  if(bracket>0n)neg+=lo(H0,bracket);
  let W=2n*o+(3n*b2+1n)/2n;
  pos+=hi(W,hTop-h(rt)[0]);
  let F4=2n*o+3n*a2+a4/8n, UF=2n*o+3n*b2+(b4+7n)/8n, YR=dl(4n*a2+a4,UF), E0=(o-Q1)/2n+lo(Q0,YR), Q02=lo(Q0,Q0);
  D+=lo(F4,Hp0+lo(e0,H0))/2n;
  G+=lo(F4,lo(Hp0,E0+Q02)+lo(lo(e0,H0),E0+lo(Q02,a2)))/2n;
  let Cy=3n*b+(hi(b2,b)+3n)/4n;
  P+=hi(2n*Cy,h(hi(b,rh))[1]);
 }
 bins.push([L,U,ceD(pos-lo(e0,neg),BigInt(NY)),D/BigInt(NY),G/BigInt(NY),ceD(hi(e1,P),BigInt(NY))]);
}
function ceD(a,b){return a>=0n?(a+b-1n)/b:a/b}
function kp(B,L,up){
 if(B===0n)return 0n;
 let v=o+(up?dl(L,B):dh(L,B)),val=up?lo(lo(v,v),lo(v,v)):hi(hi(v,v),hi(v,v));
 return up?dh(o,val):dl(o,val);
}
function inflate(z,k0,k1){return z>=0n?hi(z,k1):-lo(-z,k0)}
function jointBand(a,b){
 let A=r(a,128),B=r(b,128),G=z,C=z;
 for(let [L,U,Z,D,E,P] of bins){
  let k0=kp(A,U,false),k1=kp(B,L,true);
  G+=inflate(Z-dl(E,B+U),k0,k1);
  C+=inflate(P-dl(D,B+U),k0,k1);
 }
 let tsDen=16n*128n**4n*9n*4n**9n;
 let tailS=(5n*BigInt(b)**4n*K+tsDen-1n)/tsDen;
 let U0=ceD(4n*G,BigInt(NS))+(tailS<18209000n?tailS:18209000n),U1=ceD(4n*C,BigInt(NS))+1000n;
 return [U0,U1,U0+ceD(U1>0n?U1:0n,2n)];
}

return jointBand;})();


const gt=(x,y)=>x[0]*y[1]>y[0]*x[1], sub=(x,y)=>add(x,Q(-y[0],y[1])), zQ=Q(0);
function signed(u,V,upper){
 const endpoint=upper?(u>=0n?V[1]:V[0]):(u>=0n?V[0]:V[1]);
 return mul(Q(u,K),Q(endpoint,H));
}
function sqrtband(a,b){return[Q(isq(BigInt(a)*K*K/4n),K),Q(isq(BigInt(b)*K*K/4n)+1n,K)];}
function lnratio(a,b){
 const t=Q(b-a,b+a),t2=mul(t,t);let pow=t,acc=zQ;
 for(let k=0;k<12;k++){acc=add(acc,rat(pow,Q(2*k+1)));pow=mul(pow,t2);}
 const low=mul(Q(2),acc);
 return [low,add(low,rat(mul(Q(2),pow),mul(Q(25),sub(Q(1),t2))))];
}
const [hL,hU]=jLower.h1.map(x=>Q(x,K));
const HKL=mul(Q(25,64),mul(Q(piL,K),hL)),HKU=mul(Q(25,64),mul(Q(piH,K),hU));
const kL=mul(Q(5,16),mul(Q(isq(piL*K),K),hL)),kU=mul(Q(5,16),mul(Q(isq(piH*K)+1n,K),hU));
const st=[320,321,322,323,324];
const tabs=st.map(a=>survivals(BigInt(a),2n,223));
const pins=st.map(a=>xs.map(x=>dig(a*x)));
const parsed=rows.map(([j,D,mm,a],i)=>{
 insist(j===52+i&&mm.length===112&&a===j+2,"auth shape ordinal");
 return [j,arr(D),mm.map(arr)];
});
let BT=[0n,0n],CT=[0n,0n],RT=[zQ,zQ],JT=[zQ,zQ];
function outQ(x,upper){let a=x[0]*10n**18n,b=x[1];if(a>=0n)return String(upper?ceil(a,b):a/b);return String(upper?-((-a)/b):-ceil(-a,b));}
function showQP(l,q){console.log(l,outQ(q[0],false),outQ(q[1],true));}
function showDy(l,v){console.log(l,String(v[0]*10n**18n/H),String(ceil(v[1]*10n**18n,H)));}
for(let i=0;i<4;i++){
 const a=st[i],b=st[i+1],Ta=tabs[i],Tb=tabs[i+1],Pa=pins[i],Pb=pins[i+1];
 let WD=[0n,0n], WM=Array.from({length:112},()=>[0n,0n]);
 for(const [j,d,mm] of parsed){
  const W=bandMass(Ta,Tb,2*j);WD=addPair(WD,product(W,d));
  for(let k=0;k<112;k++)WM[k]=addPair(WM[k],product(W,mm[k]));
 }
 let Bband=[...WD],Cband=[...WD];
 for(let k=0;k<112;k++){
  const l=Pa[k],u=Pb[k+1];
  insist(l[0]<=u[1]&&l[2]<=u[3],"pin interval parity "+i+"/"+k);
  Bband=addPair(Bband,[WM[k][0]*l[0]/K,ceil(WM[k][1]*u[1],K)]);
  Cband=addPair(Cband,[WM[k][0]*l[2]/K,ceil(WM[k][1]*u[3],K)]);
 }
 Bband[1]+=ceil(omitted,4n);
 Cband=[Cband[0]/2n,ceil(Cband[1],2n)+ceil(omitted,8n)];
 insist(Bband[0]<Bband[1]&&Cband[0]<Cband[1]&&2n*Cband[0]<=Bband[1],"shape interval parity "+i);
 const [u0l,u1l]=jLower.jointBand(a*32,b*32),[u0h,u1h]=upperRows(a*32,b*32);
 insist(u0l<=u0h&&u1l<=u1h,"signed radial interval parity "+i);
 let rr=[add(signed(u0l,Bband,false),signed(u1l,Cband,false)),add(signed(u0h,Bband,true),signed(u1h,Cband,true))];
 let [sL,sU]=sqrtband(a,b),[lnL,lnU]=lnratio(a,b);
 let jj=[add(sub(rr[0],mul(HKU,mul(sU,Q(Bband[1],H)))),mul(kL,lnL)),
         add(sub(rr[1],mul(HKL,mul(sL,Q(Bband[0],H)))),mul(kU,lnU))];
 insist(!gt(rr[0],rr[1])&&!gt(jj[0],jj[1]),"signed native J interval parity "+i);
 BT=addPair(BT,Bband);CT=addPair(CT,Cband);
 RT=[add(RT[0],rr[0]),add(RT[1],rr[1])];JT=[add(JT[0],jj[0]),add(JT[1],jj[1])];
 showQP("SIGNED_J_QUARTER_"+i+"_OUTWARD_1E18",jj);
}
// This compares the independently subdivided full-band shape envelopes to the cold whole-band witness.
function overlapMass(A,L,U){insist(A[0]*10n**18n<=U*H&&A[1]*10n**18n>=L*H,"prior aggregate shape witness mismatch");}
overlapMass(BT,615315923877359n,615837710560137n);overlapMass(CT,306400971191113n,306752965271520n);
showDy("ALL_MODE_B_QUARTER_SUM_OUTWARD_1E18",BT);showDy("ALL_MODE_C_QUARTER_SUM_OUTWARD_1E18",CT);
showQP("SIGNED_R_b80_81_OUTWARD_1E18",RT);showQP("SIGNED_J_b80_81_OUTWARD_1E18",JT);
console.log("OMITTED_ALL_OTHER_MODE_B_WHOLE_UPPER_1E18",String(ceil(omitted*10n**18n,H)));
console.log("COMPACT_NATIVE_SIGNED_J_b80_81_PASS",rows.length,rows.reduce((s,r)=>s+r[3],0),4,dcache.size);
console.log("NODE_RSS_MAX_KIB",process.resourceUsage().maxRSS);
