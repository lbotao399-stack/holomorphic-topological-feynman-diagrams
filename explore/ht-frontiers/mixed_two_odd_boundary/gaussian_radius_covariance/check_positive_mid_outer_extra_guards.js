
const K=1000000000n, z=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;if(L<0n||U<L)throw Error('exponential interval bad before squaring'); for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}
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
  if(bracket<0n)throw Error('negative bracket means direction error'); neg+=hi(H1,bracket);
  let W=2n*o+3n*a2/2n;
  pos+=lo(W,max0(h(o)[0]-h(rh)[1]));
  let F4=2n*o+3n*a2+a4/8n, UF=2n*o+3n*b2+(b4+7n)/8n, YR=dh(4n*b2+b4,F4), E0=(o-Q0+1n)/2n+hi(Q1,YR), Q12=hi(Q1,Q1);
  D+=ceD(hi(UF,Hp1+hi(e1,H1)),2n);
  G+=ceD(hi(UF,hi(Hp1,E0+Q12)+hi(hi(e1,H1),E0+hi(Q12,b2))),2n);
  let Cy=3n*a+lo(a2,a)/4n;
  P+=lo(2n*Cy,max0(h(lo(a,rt))[0]));
 }
 bins.push([L,U,flD(pos-hi(e1,neg),BigInt(NY)),ceD(D,BigInt(NY)),ceD(G,BigInt(NY)),lo(exp(4n*U)[0],P)/BigInt(NY),pos/BigInt(NY),ceD(hi(e1,neg),BigInt(NY))]);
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
 let A=r(a,32),B=r(b,32),G=z,C=z;
 for(let [L,U,Z,D,E,P] of bins){
  let k0=kp(A,U,false),k1=kp(B,L,true);
  G+=inflate(Z-dh(E,A+L),k0,k1);
  C+=inflate(P-dh(D,A+L),k0,k1);
 }

 let tail=0n;
 for(let [l,h] of [[4,5],[5,6],[6,8],[8,12],[12,16]])tail+=hi(kp(B,r(l*l),true),dh(r(h-l),r(l*h)));
 let end=(BigInt(b)**4n*K+32n**4n*9n*16n**9n-1n)/(32n**4n*9n*16n**9n);
 tail+=end;
 let U0=flD(4n*G,BigInt(NS))-ceD(87n*tail,100n)-1n,U1=flD(4n*C,BigInt(NS))-ceD(576n*tail,1000n);
 return [U0,U1,U0+flD(U1<0n?U1:0n,2n)];
}


let Sm=z,Pr=z,M=z;
for(let [L,U,Z,D,E,P,Sm0,M0] of bins){Sm+=lo(kp(r(16),U,false),Sm0);Pr+=lo(kp(r(2),U,false),P);M+=M0;}

let SmL=flD(4n*Sm,BigInt(NS)),PrL=flD(4n*Pr,BigInt(NS)),MU=ceD(4n*M,BigInt(NS))+1n;
if(SmL<=435800000n||PrL<=355400000n||MU>=332400000n)throw Error("outer Gaussian primitive endpoint");
function tMass(a,upper){
 let x=r(a,32),w=isq(x*K),v=upper?dl(o,w):0n;
 v=upper?dh(o,w):dl(o,w+1n);
 let m=upper?hi:lo; // nonnegative products
 let v2=m(v,v),v3=m(v2,v),v5=m(v3,v2);
 return m(904000000n,v)+m(280000000n,v2)+m(390000000n,v3)+m(44000000n,v5);
}
let expense=0n;
for(let [a,b,w] of [[128,144,64],[144,160,54],[160,176,45],[176,192,37],[192,208,31],[208,224,25],[224,240,19],[240,256,15],[256,288,13],[288,320,5]]) {
 let [x,y]=jointBand(a,b);
 if(x<=-BigInt(w)*1000000n||y<=0n)throw Error("mid lower band "+a);
 expense+=hi(BigInt(w)*1000000n,tMass(a,true)-tMass(b,false));
}
if(expense>=9000000n)throw Error("mid expense");
for(let [a,b] of [[320,352],[352,384],[384,416],[416,448],[448,480],[480,512],[512,576],[576,640],[640,704],[704,768],[768,832],[832,896],[896,960],[960,1024]]){
 let [x,y]=jointBand(a,b);if(x<=0n||y<=0n)throw Error("positive mid lower band "+a);
}
if(tMass(1024,true)>=171000000n)throw Error("outer B tail");
console.log("mid and outer lower PASS",String(expense),String(SmL),String(PrL),String(MU));