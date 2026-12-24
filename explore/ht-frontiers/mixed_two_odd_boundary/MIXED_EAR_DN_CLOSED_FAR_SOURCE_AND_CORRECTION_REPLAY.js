// Exact rational identities for the physical angular source polynomial and native pin moments.
// No libraries, logs, pi or floating-point arithmetic enter the assertions.
const ab=x=>x<0n?-x:x, gcd=(a,b)=>b?gcd(b,a%b):ab(a);
function Q(a,b=1n){a=BigInt(a);b=BigInt(b);let g=gcd(a,b)*(b<0n?-1n:1n);return [a/g,b/g]}
const ze=Q(0),on=Q(1),A=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),N=a=>Q(-a[0],a[1]),S=(a,b)=>A(a,N(b));
function B(n,k){let a=1n;for(let j=1;j<=k;j++)a=a*BigInt(n+1-j)/BigInt(j);return a}
const P=(xs)=>xs.map(a=>Array.isArray(a)?Q(...a):Q(a));
const sum=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>A(a[i]||ze,b[i]||ze));
const scale=(a,b)=>a.map(x=>M(x,b));
const mul=(a,b)=>{let v=Array.from({length:a.length+b.length-1},()=>ze);for(let i=0;i<a.length;i++)for(let j=0;j<b.length;j++)v[i+j]=A(v[i+j],M(a[i],b[j]));return v};
const pw=(a,k)=>{let v=[on];for(let j=0;j<k;j++)v=mul(v,a);return v};
const mon=(n,c)=>Array.from({length:n+1},(_,i)=>i===n?c:ze);
const eq=(a,b,label)=>{if(sum(a,scale(b,Q(-1))).some(x=>x[0]))throw Error(label)};
const R=(a,k)=>Array.from({length:a.length},(_,j)=>a.slice(j).reduce((v,x,i)=>A(v,M(x,Q(B(j+i,j)*BigInt(k)**BigInt(i)))),ze));
const onePlus=P([1,1]),oneMinusSquare=P([1,0,-1]);
const arcs=[P([1]),P([[1,2]]),P([[3,8],[1,8]]),P([[5,16],[1,4],[1,16]]),P([[35,128],[47,128],[25,128],[5,128]])];
for(let j=0;j<4;j++){
 const a=Q(B(2*j,j),4n**BigInt(j)),b=Q(B(2*j+2,j+1),4n**BigInt(j+1));
 eq(mul(oneMinusSquare,arcs[j+1]),sum(mul(onePlus,arcs[j]),scale(pw(onePlus,j+2),S(b,a))),'angular recurrence');
}
const integrateTheta=p=>p.reduce((v,c,j)=>sum(v,scale(mul(arcs[j],pw(onePlus,4-j)),c)),[ze]);
const x=P([[-1,2],1]);
const primitive=[P([0]),P([4]),P([0,6]),scale(sum(sum(pw(x,2),scale(x,Q(1,2))),P([[1,4]])),Q(4)),mul(P([0,1]),sum(pw(x,2),P([[1,4]])))];
const expect=[P([1,-1]),P([0,-2]),P([[3,4],[-3,2]]),P([0,[-1,2]]),P([[3,128],[-1,16]])];
for(let j=0;j<5;j++){
 const lhs=sum(mul(oneMinusSquare,scale(integrateTheta(pw(x,j)),Q(B(4,j)))),scale(mul(P([0,0,1]),integrateTheta(primitive[j])),Q(-1)));
 eq(lhs,mul(expect[j],pw(onePlus,5)),'physical angular coefficient');
}
const deNum=sum(pw(onePlus,6),scale(P([1,[69,64],[15,32],[5,64]]),Q(-1)));
function integralPlain(j){
 if(j===-1)throw Error('unexpected log2 in ordinary part');
 if(j>=0)return Q(2n**BigInt(j+1)-1n,j+1);
 return Q(2n**BigInt(-j-1)-1n,BigInt(-j-1)*2n**BigInt(-j-1));
}
function integralLog(j){
 if(j>=0){let val=ze;for(let k=0;k<=j;k++)val=A(val,Q(-B(j,k),(k+1)**2));return [val,ze];}
 if(j===-1)throw Error('unexpected pi squared term');
 let r=ze;for(let k=2;k<=-j-1;k++)r=A(r,integralPlain(-k));
 return [M(r,Q(-1,-j-1)),Q(-1,-j-1)];
}
function moment(k){
 let aa=[ze],bb=[ze];
 for(let i=0;i<=3;i++)for(let j=0;j<=3;j++){
  const n=k+1+2*i,m=1+2*j,c=Q(48n*B(3,i)*BigInt((-1)**i*[1,-1,-1,1][j]),5);
  if(n===m)bb=sum(bb,mon(m,N(c)));
  else aa=sum(aa,sum(mon(m,M(c,Q(1,n-m))),mon(n,M(c,Q(-1,n-m)))));
 }
 let a=R(mul(deNum,aa),-1),b=R(mul(deNum,bb),-1),v=ze,l=ze;
 for(let i=0;i<a.length;i++)if(a[i][0])v=A(v,M(a[i],integralPlain(i-6)));
 for(let i=0;i<b.length;i++)if(b[i][0]){const [r,c]=integralLog(i-6);v=A(v,M(b[i],r));l=A(l,M(b[i],c));}
 if(l[0])throw Error('uncancelled log2 coefficient');
 return v;
}
let m0=moment(0),m1=moment(1),m3=moment(3);
eq([m0,m1,m3],P([[13,100],[94,1575],[1,55]]),'pin moments');
eq([M(S(m1,m3),Q(1,2))],P([[719,34650]]),'K');
const J=sum(scale(P([1,0,[3,4],0,[3,128]]),m0),scale(P([1,2,[3,2],[1,2],[1,16]]),N(m1)));
eq(J,scale(P([56704,-96256,6432,-24064,-551]),Q(1,806400)),'physical quartic');
const ev=(p,x)=>p.reduceRight((v,c)=>A(c,M(x,v)),ze);
if(!(ev(J,Q(281,500))[0]>0n&&ev(J,Q(567,1000))[0]<0n))throw Error('endpoint root bracket');
if(!((A(J[1],M(J[2],Q(4)))[0]<0n)&&(J[1][0]<0n)&&(J[3][0]<0n)&&(J[4][0]<0n)))throw Error('strict monotonicity');
console.log('All exact identities passed: five angular coefficients, three pin moments, K, quartic and source signs.');
