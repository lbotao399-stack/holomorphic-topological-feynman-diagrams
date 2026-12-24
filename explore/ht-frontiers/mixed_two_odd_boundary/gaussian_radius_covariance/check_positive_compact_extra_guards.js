// Standalone exact check of the covariance-weighted Mellin reduction at s=0.
// No imports or floating-point arithmetic in any equality.
const A=x=>x<0n?-x:x, gcd=(x,y)=>y?gcd(y,x%y):A(x);
function Q(x,y=1n){x=BigInt(x);y=BigInt(y);if(!y)throw Error('zero denominator');const g=gcd(x,y)*(y<0n?-1n:1n);return [x/g,y/g]}
const add=(x,y)=>Q(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),mul=(x,y)=>Q(x[0]*y[0],x[1]*y[1]),eq=(x,y)=>x[0]===y[0]&&x[1]===y[1],rat=(x,y)=>Q(x[0]*y[1],x[1]*y[0]);
const choose=(n,k)=>{let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n-j+1)/BigInt(j);return a;};
const ints=(n,f)=>Array.from({length:n},(_,j)=>f(j));
const prepP=[];function PfastPlan(k){
 let F=1n;for(let n=2;n<=k+2;n++)F*=BigInt(n);
 let C=Array.from({length:k+2},(_,i)=>Array.from({length:i+1},(_,j)=>choose(i,j))),T=[];
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  const K=k+1-i,N=i-l-h,m=k+1-l;
  const H1=ints(K,j=>2+2*j),H2=ints(i-l,j=>2+2*j),I1=ints(K+h,j=>3+2*j),I2=ints(N,j=>1+2*j);
  const dh=Math.ceil(m/2),di=Math.floor(m/2);
  (K>=i-l?H1:H2).splice(0,dh);
  if(K+h>=di)I1.splice(0,di);else I2.splice(1,di);
  T.push([C[k+1][i]*C[i][l]*C[i-l][h]*(F/BigInt(k+2+l-i+h))*2n**BigInt(l),
     [...H1,...H2,...I1,...I2].map(BigInt),ints(l,j=>BigInt(1+2*j))]);
 }
 return [T,F*2n**BigInt(2*k+2)]
}
function P(k,s){
 if(!prepP[k])prepP[k]=PfastPlan(k);
 let [T,F]=prepP[k],sum=0n,S=2n*BigInt(s);
 for(let [w,H,I] of T){for(let n of H){w*=n-S;if(!w)break;}if(w)for(let n of I)w*=n+S;sum+=w;}
 return Q(sum,F);
}
function coeff(k,j){let d=1n;for(let l=1;l<=k+4;l++)if(l!==j)d*=BigInt(l-j);return mul(Q(96,5n*d),P(k,j))}
function G(t){if(t===1||t===2)return [Q(1),t===1?1:0];if(t<1)throw Error('pole');let [v,p]=G(t-2);return [mul(Q(t-2,2),v),p]}
function B(a,b){let [x,i]=G(a),[y,j]=G(b),[z,k]=G(a+b);return [rat(mul(x,y),z),i+j-k]}
function native(k){let S=Q(0),deg=null;
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
  let x=Q(choose(k+1,i)*choose(i,l)*choose(i-l,h),k+2+l-i+h),p=0;
  for(let [u,v] of [[3,7+2*k],[3+2*i,4+2*k-2*i],[1+2*l,2+2*i-2*l],[5+2*k-2*i+2*h,1+2*i-2*l-2*h]]){const [w,e]=B(u,v);x=mul(x,w);p+=e}
  if(deg===null)deg=p;if(deg!==p)throw Error('inconsistent pi power');S=add(S,x);
 }
 if(deg!==4)throw Error('wrong pi power');return S;
}

const sub=(a,b)=>add(a,mul(Q(-1),b));const V=(q)=>q.map(String).join('/');
const mom=(k,j2)=>ints(k+4,j=>mul(coeff(k,j+1),Q(2,2*(j+1)+j2))).reduce(add,Q(0));
const ex=mom(0,1), ex3=mom(0,3), xc=add(sub(ex,mul(Q(4),mom(1,1))),mul(Q(4),mom(2,1)));
let k=mul(Q(4),ex),j=mul(Q(16,3),ex3),l=mul(Q(8),xc);


const z=Q(0),one=Q(1),S0=Q(1,4),J0=22,K0=120;
const gt=(x,y)=>sub(x,y)[0]>0n, aq=x=>Q(A(x[0]),x[1]), pw=(x,n)=>{let y=one;for(let i=0;i<n;i++)y=mul(y,x);return y;};
const fac=[1n];for(let j=1;j<=K0*3;j++)fac.push(fac[j-1]*BigInt(j));
const cCache=[],dCache=[];
function cov(j){let a=[];for(let k=0;k<=2*j;k++){
 if(!cCache[k]){cCache[k]=ints(k+4,i=>coeff(k,i+1));prepP[k]=null;}
 for(let i=0;i<cCache[k].length;i++)a[i]=add(a[i]||z,mul(cCache[k][i],Q(choose(2*j,k)*(-2n)**BigInt(k))));
}return a;}




const K=1000000000n, zz=0n,o=K, r=(n,d=1)=>BigInt(n)*K/BigInt(d);
const lo=(a,b)=>a*b/K, hi=(a,b)=>(a*b+K-1n)/K, dl=(a,b)=>a*K/b, dh=(a,b)=>(a*K+b-1n)/b;
const isq=n=>{if(n===0n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2)),y;while((y=(x+n/x)/2n)<x)x=y;return x};
function exp(x){let a=x/32n,b=(x+31n)/32n,L=o,U=o, tl=o,tu=o;for(let i=1n;i<=12n;i++){tl=lo(tl,a)/i;tu=(hi(tu,b)+i-1n)/i;if(i%2n){L-=tu;U-=tl}else{L+=tl;U+=tu}} L-=hi(tu,b)/13n+1n;if(L<0n||U<L)throw Error('exponential interval bad before squaring'); for(let k=0;k<5;k++){L=lo(L,L);U=hi(U,U)}return [L,U]}

const NS=128,NX=32,M=12,piL=3141590000n,piH=3141600000n;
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
const co=[],mass=[];
for(let n=0;n<=M;n++){
 let d=cov(n),k=d.length-1;
 let bern=ints(k+1,i=>ints(i+1,j=>mul(d[j],Q(choose(i,j),choose(k,j)))).reduce(add,z));
 if(bern.some(x=>x[0]<0n))throw Error("cov density");
 let F=[z,...d.map((v,j)=>rat(v,Q(j+1)))],ev=x=>F.reduceRight((s,v)=>add(mul(s,x),v),z);
 let cumulative=ints(NX+1,k=>ev(Q(k,NX)));
 mass[n]=ints(NX,k=>sub(cumulative[k+1],cumulative[k]));
 let cA=ints(2*n+1,j=>{let [v]=B(3+2*j,7),[q]=B(3,7);return mul(Q(choose(2*n,j)*(-2n)**BigInt(j)),rat(v,q));}).reduce(add,z);
 co[n]=sub(cA,cumulative[NX]);if(co[n][0]<0n)throw Error("bare sign");
}
function weight(n,l,h){
 let a=Q(l,64),b=Q(h,64),A=Q(1),B=Q(1),x=Q(1),y=Q(1);
 for(let i=1;i<=n;i++){x=mul(x,rat(a,Q(i)));y=mul(y,rat(b,Q(i)));A=add(A,x);B=add(B,y);}
 let al=Q(exL(BigInt(l)*K/64n),K),au=Q(exU(BigInt(l)*K/64n),K),bl=Q(exL(BigInt(h)*K/64n),K),bu=Q(exU(BigInt(h)*K/64n),K);
 let d=mul(Q(1,2),sub(mul(A,al),mul(B,bu))),u=mul(Q(1,2),sub(mul(A,au),mul(B,bl)));
 return [d[0]>=0n?d:z,u];
}
let rows=(()=>{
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


let groups=[0];for(let i=1;i<=16;i++)groups.push(i);for(let i=18;i<=64;i+=2)groups.push(i);for(let i=68;i<=128;i+=4)groups.push(i);for(let i=136;i<=256;i+=8)groups.push(i);for(let i=272;i<=512;i+=16)groups.push(i);
let rows=[[0,1,-2955000000n,0n]];for(let n=1;n+1<groups.length;n++){let a=groups[n],b=groups[n+1],q=jointBand(a,b);rows.push([a,b,q[0],q[1]]);}return rows;})();

let total=z,BtotL=z,BtotH=z;
let n=2*M+2,facN=1n;for(let j=1;j<=n;j++)facN*=BigInt(j);
let tmax=mul(Q(exU(8n*K)*8n**BigInt(n),K*facN),Q(n+1,n+1-8));
function num(x){return Number(x[0]*1000000000n/x[1])/1e9;}
for(let [a,b,U0,U1] of rows){
 if(a>=512)continue;
 let Blo=z,Bhi=z,Clo=z,Chi=z;
 for(let n=0;n<=M;n++){
  let [wL,wH]=weight(2*n,a,b), BL=co[n],BH=co[n],CL=co[n],CH=co[n];
  for(let j=0;j<NX;j++){let [dl1,_,dl3,__]=dig(a*j),[___,dh1,____,dh3]=dig(b*(j+1)),m=mass[n][j];
   BL=add(BL,mul(m,Q(dl1,K)));BH=add(BH,mul(m,Q(dh1,K)));CL=add(CL,mul(m,Q(dl3,K)));CH=add(CH,mul(m,Q(dh3,K)));
  }
  Blo=add(Blo,mul(wL,BL));Bhi=add(Bhi,mul(wH,BH));Clo=add(Clo,mul(Q(1,2),mul(wL,CL)));Chi=add(Chi,mul(Q(1,2),mul(wH,CH)));
 }
 Bhi=add(Bhi,mul(Q(b-a,64),tmax));Chi=add(Chi,mul(Q(b-a,128),tmax));
 let R=add(mul(Q(U0,K),U0<0?Bhi:Blo),mul(Q(U1,K),U1<0?Chi:Clo));
 total=add(total,R);BtotL=add(BtotL,Blo);BtotH=add(BtotH,Bhi);

}
if(!gt(total, Q(-119,1000)))throw Error("compact actual lower"); console.log("compact lower PASS",num(total),num(BtotL),num(BtotH),dcache.size);
