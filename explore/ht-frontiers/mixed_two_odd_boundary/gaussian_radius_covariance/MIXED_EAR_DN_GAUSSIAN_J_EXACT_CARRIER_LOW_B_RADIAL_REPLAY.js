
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
 let A=r(a,32),B=r(b,32),G=z,C=z;
 for(let [L,U,Z,D,E,P] of bins){
  let k0=kp(A,U,false),k1=kp(B,L,true);
  G+=inflate(Z-dl(E,B+U),k0,k1);
  C+=inflate(P-dl(D,B+U),k0,k1);
 }
 let tailS=(5n*BigInt(b)**4n*K+16n*32n**4n*9n*4n**9n-1n)/(16n**5n*9n*4n**9n);
 let U0=ceD(4n*G,BigInt(NS))+(tailS<18209000n?tailS:18209000n),U1=ceD(4n*C,BigInt(NS))+1000n;
 return [U0,U1,U0+ceD(U1>0n?U1:0n,2n)];
}
for(let [a,b,g] of [[0,1,20],[1,2,20],[2,4,20],[4,8,20],[8,16,20],[16,24,20],[24,32,20],[32,48,64],[48,64,64],[64,96,169],[96,128,169],[128,192,257],[192,256,257],[256,384,327],[384,512,327],[512,768,373],[768,1024,373],[1024,1536,409],[1536,2048,409]]){
 let ans=jointBand(a,b)[2]; if(1000n*ans>=BigInt(g)*K)throw Error("joint band "+a+" "+b);
}
const steps=[20n,64n,169n,257n,327n,373n,409n,518n], masses=[991n,856n,856n,573n,373n,250n,171n,119n];
let sum=0n;for(let i=0;i<steps.length;i++)sum+=(steps[i]-(steps[i-1]||0n))*masses[i];
if(sum+493885n>=749000n)throw Error("global bound");
console.log("19 band guards PASS",String(sum),String(sum+493885n));
for(let [a,b,g] of [[1,2,43],[2,4,37],[4,8,28],[8,16,15],[16,24,9],[24,32,2]])if(100n*jointBand(a,b)[1]>=-BigInt(g)*K)throw Error("signed C band");
console.log("signed C bands PASS");