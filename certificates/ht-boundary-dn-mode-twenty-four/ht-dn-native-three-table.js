// Exact correlated shape masses and outward-padded directed fixed-b/L derivative quadrature.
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
function legacyP(k,s){
 if(!prepP[k])prepP[k]=PfastPlan(k);
 let [T,F]=prepP[k],sum=0n,S=2n*BigInt(s);
 for(let [w,H,I] of T){for(let n of H){w*=n-S;if(!w)break;}if(w)for(let n of I)w*=n+S;sum+=w;}
 return Q(sum,F);
}

// Replace repeated per-term linear factor multiplication by exact lookup of
// contiguous segments of even-2s and odd-2s factors, and an external odd+2s list.
const LIM=64, stride=LIM+1;
const planCache=[],segmentCache=[];
function segmentTables(s) {
 if(segmentCache[s])return segmentCache[s];
 const E=Array(stride*stride),OM=Array(stride*stride),OP=Array(stride*stride);
 for(let a=0;a<=LIM;a++){
   let e=1n,om=1n,op=1n;
   E[a*stride+a]=e;OM[a*stride+a]=om;OP[a*stride+a]=op;
   for(let b=a;b<LIM;b++){
      e*=BigInt(2+2*b-2*s); om*=BigInt(1+2*b-2*s); op*=BigInt(1+2*b+2*s);
      E[a*stride+b+1]=e; OM[a*stride+b+1]=om; OP[a*stride+b+1]=op;
   }
 }
 return segmentCache[s]=[E,OM,OP];
}
function plan(k) {
 if(planCache[k])return planCache[k];
 let F=1n;for(let n=2;n<=k+2;n++)F*=BigInt(n);
 const C=Array.from({length:k+2},(_,i)=>Array.from({length:i+1},(_,j)=>choose(i,j))),T=[];
 for(let i=0;i<=k+1;i++)for(let l=0;l<=i;l++)for(let h=0;h<=i-l;h++){
   const K=k+1-i,H=i-l,N=H-h,m=k+1-l;
   const dh=Math.ceil(m/2),di=Math.floor(m/2);
   const a=K>=H?dh:0,b=K>=H?0:dh;
   const oddTrim=K+h>=di;
   // I1 originally starts at odd index 1. I2 starts at zero; if trimmed
   // its first factor is retained and the interval [1,1+di) is removed.
   const c=oddTrim?1+di:1;
   const t=oddTrim?0:Math.min(1+di,N);
   const keepFirst=oddTrim?0:Math.min(1,N);
   if(a>K||b>H||c>K+h+1||K+h+1>LIM||N>LIM)
      throw Error("segment descriptor outside the original factor list");
   T.push([C[k+1][i]*C[i][l]*C[i-l][h]*(F/BigInt(k+2+l-i+h))*2n**BigInt(l),
      a*stride+K,b*stride+H,c*stride+K+h+1,t*stride+N,keepFirst,l]);
 }
 return planCache[k]=[T,F*2n**BigInt(2*k+2)];
}
function P(k,s) {
 const [T,F]=plan(k),[E,OM,OP]=segmentTables(s);
 let z=0n;
 for(const [w,a,b,c,d,first,l] of T){
   const e=E[a]*E[b];
   if(e)z+=w*e*OM[c]*OM[d]*OM[first]*OP[l];
 }
 return Q(z,F);
}

function clearPlan(k){planCache[k]=null;prepP[k]=null;}
module.exports={P,legacyP,clearPlan,Q,eq};
