function endpointTest(N=160,NH=80,NN=512){
const D=10n**65n;
function floor(a,b){if(b<0n)return floor(-a,-b);let q=a/b;return a<0n&&a%b?q-1n:q}const ceil=(a,b)=>-floor(-a,b);const I=(n,d=1)=>[floor(BigInt(n)*D,BigInt(d)),ceil(BigInt(n)*D,BigInt(d))];const plus=(a,b)=>[a[0]+b[0],a[1]+b[1]],minus=(a,b)=>[a[0]-b[1],a[1]-b[0]],q=(a,n,d=1)=>prod(a,I(n,d));function prod(a,b){let r=a.flatMap(x=>b.map(y=>x*y)).sort((a,b)=>a<b?-1:a>b?1:0);return [floor(r[0],D),ceil(r[3],D)];}function inv(a){if(a[0]<=0n)throw Error("nonpositive divisor");return [floor(D*D,a[1]),ceil(D*D,a[0])];}
function isqrt(n){if(n<2n)return n;let a=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let b=(a+n/a)>>1n;if(b>=a)return a;a=b;}}const sqrt=a=>{if(a[0]<0n)throw Error("sqrt");return [isqrt(a[0]*D),isqrt(a[1]*D)+1n];};
function atanInv(m){let a=I(0),M=BigInt(m),u=M;for(let k=0;k<100;k++){a=plus(a,I(k%2?-1:1,BigInt(2*k+1)*u));u*=M*M;}let err=ceil(D,201n*u);return [a[0]-err,a[1]+err];}
const P=minus(q(atanInv(5),16),q(atanInv(239),4)),r2=sqrt(I(2)),r5=sqrt(I(5)),r6=sqrt(I(6)),s=plus(I(1),r2);
let alpha=q(r2,1,2),beta=minus(I(3),q(r2,2));
let coeff=I(1),b=I(1),moment=I(1),E=I(1);for(let n=1;n<=2*N;n++){b=q(b,-(2*n-1),3*n);coeff=plus(b,prod(alpha,coeff));if(n%2===0){const k=n/2;moment=q(moment,2*k-1,2*(k+1));E=plus(E,prod(coeff,moment));}}
E=prod(prod(P,prod(s,inv(r6))),E);const Eerr=ceil(72n*D,2n**BigInt(N));E=[E[0]-Eerr,E[1]+Eerr];
coeff=I(1);b=I(1);moment=I(1);let H=I(1);for(let n=1;n<=NH;n++){b=q(b,2*n-3,10*n);coeff=plus(b,prod(beta,coeff));moment=q(moment,2*n-1,2*(n+1));H=plus(H,prod(coeff,moment));}
H=prod(q(prod(r5,inv(s)),1,2),H);const Herr=ceil(3n*D,5n**BigInt(NH));H=[H[0]-Herr,H[1]+Herr];
function show(a){let t=a.toString().padStart(66,"0");return t.slice(0,-65)+"."+t.slice(-65);}

function widen(a){return [a[0]-1n,a[1]+1n];}
const tau=q(P,2,NN),tv=prod(tau,tau);let co=I(1),si=tau,rc=co,rs=si;
for(let n=1;n<=60;n++){rc=q(prod(rc,tv),-1,(2*n-1)*(2*n));rs=q(prod(rs,tv),-1,(2*n)*(2*n+1));co=plus(co,rc);si=plus(si,rs);}
co=widen(co);si=widen(si);
let x=I(1),y=I(0),eTest=I(0),hTest=I(0);
for(let i=0;i<NN;i++){
 const x2=prod(x,x), y2=prod(y,y);
 eTest=plus(eTest,prod(y2,prod(inv(minus(I(1),prod(alpha,x))),inv(sqrt(plus(I(1),q(x,2,3)))))));
 hTest=plus(hTest,prod(y2,prod(sqrt(minus(I(1),q(x2,1,5))),inv(minus(I(1),prod(beta,x2))))));
 const nx=minus(prod(x,co),prod(y,si));y=plus(prod(y,co),prod(x,si));x=nx;
}
eTest=prod(q(prod(P,prod(s,inv(r6))),2,NN),eTest);
hTest=prod(q(prod(r5,inv(s)),1,NN),hTest);
if(eTest[0]<E[0]||eTest[1]>E[1]||hTest[0]<H[0]||hTest[1]>H[1])throw Error("independent quadrature test lies outside the proven interval");
const phys=minus(E,q(prod(P,minus(r2,I(1))),2));
return {E:E.map(show),H:H.map(show),F:phys.map(show),directPeriodicQuadratureE:eTest.map(show),directPeriodicQuadratureH:hTest.map(show),Nquad:NN};
}
console.log(JSON.stringify(endpointTest()));
