'use strict';
const result=(()=>{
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


function PcondFast(k,s){
 const S=2n*BigInt(s),L=k+1;
 function prep(start,n){
  let P=[1n],Z=[0];
  for(let j=0;j<n;j++){const v=BigInt(start+2*j)-S;P.push(P[j]*(v||1n));Z.push(Z[j]+(v===0n?1:0));}
  return (lo,hi)=>lo>hi?1n:(Z[hi+1]>Z[lo]?0n:P[hi+1]/P[lo]);
 }
 const E=prep(2,L+1),O=prep(3,L+1);
 const H2=(lo,hi)=>E(Math.ceil(lo/2),Math.floor(hi/2))*O(Math.ceil((lo-1)/2),Math.floor((hi-1)/2));
 let F=1n;
 for(let n=2;n<=L+1;n++){const v=BigInt(n);F=F/gcd(F,v)*v;}
 const div=ints(L+2,h=>h===0?0n:F/BigInt(h));
 let total=0n, cpL=1n, ell=1n;
 for(let l=0;l<=L;l++){
  const m=L-l,dh=Math.ceil(m/2),di=Math.floor(m/2);
  let cpM=1n;
  for(let r=0;r<=m;r++){
   const h=m-r;
   const H=h>=dh?E(dh,h-1)*H2(h,m-1):H2(h,2*h-1)*O(h,dh-2)*H2(2*dh-1,m-1);
   if(H!==0n){
    const I=r>=di?O(di,r-1)*(h===0?1n:(1n-S)*O(0,h-2)):O(0,r-1)*(1n-S)*O(di,h-2);
    if(I!==0n)total+=(cpL*cpM*ell*H*I*div[r+l+1])<<BigInt(l+r);
   }
   if(r<m)cpM=cpM*BigInt(m-r)/BigInt(r+1);
  }
  if(l<L){cpL=cpL*BigInt(L-l)/BigInt(l+1);ell*=BigInt(1+2*l)+S;}
 }
 return Q(total,F<<BigInt(2*L));
}
function Pcond(k,s){
 const S=2n*BigInt(s),L=k+1;
 let ans=Q(0);
 for(let l=0;l<=L;l++){
  const m=L-l,dh=Math.ceil(m/2),di=Math.floor(m/2);
  for(let r=0;r<=m;r++){
   const h=m-r;
   const H=[...ints(h,j=>2+2*j),...ints(r,j=>2+h+j)];
   const I=[...ints(r,j=>3+2*j),...ints(h,j=>1+2*j)];
   for(let j=0;j<dh;j++){const i=H.indexOf(2+2*j);if(i<0)throw Error('H cancellation');H.splice(i,1);}
   for(let j=0;j<di;j++){const i=I.indexOf(3+2*j);if(i<0)throw Error('I cancellation');I.splice(i,1);}
   let n=choose(L,l)*choose(m,r);
   for(let j=0;j<l;j++)n*=BigInt(1+2*j)+S;
   for(const x of H)n*=BigInt(x)-S;
   for(const x of I)n*=BigInt(x)-S;
   ans=add(ans,Q(n,BigInt(r+l+1)*2n**BigInt(2*m-r+l)));
  }
 }
 return ans;
}
function bernFromRows(j,Prows){
 const n=2*j,d=n+3,den=ints(n+1,k=>Prows[k].D);
 const D=den.reduce((a,b)=>a/gcd(a,b)*b,1n);
 let y=ints(d+1,i=>{
  let z=0n,m=1n,c=1n,p=1n<<BigInt(n);if(n%2)p=-p;
  for(let k=n;k>=Math.max(0,i-3);k--){
   z+=Prows[k].A[i]*m*c*p*(D/den[k]);
   if(k>0){c=c*BigInt(k)/BigInt(n-k+1);p/=-2n;m*=BigInt(k+3-i);}
  }
  return z;
 });
 let out=[];
 for(let r=0;y.length;r++){
  out.push((r%2?-1n:1n)*y[0]);y=y.slice(1).map((v,i)=>v-y[i]);
 }
 return [out,5n*D*fac[d],96n];
}
{
 const K=100,t=Date.now(),bank=[],modes=[],M=1000000007n,M2=1000000009n;let H=1n,H2=1n,modeH=1n,modeH2=1n,nr=0,anchor=0;
 const trim=x=>((x%M)+M)%M,trim2=x=>((x%M2)+M2)%M2;
 const hash=x=>{H=trim(1009n*H+x);H2=trim2(1013n*H2+x);};
 function Prow(k){
  const L=k+1,D=(Array.from({length:L},(_,i)=>BigInt(i+2)).reduce((a,b)=>a/gcd(a,b)*b,1n))<<BigInt(2*L);
  const A=ints(k+4,i=>{const [a,b]=PcondFast(k,i+1);if(D%b)throw Error("common scale");return a*(D/b)});
  let u=A.slice();for(let i=0;i<L+1;i++)u=u.slice(1).map((v,j)=>v-u[j]);
  if(u.length!==2||u.some(Boolean))throw Error("degree identity");
  if([25,50,75,100].includes(k)) for(const s of [1,k+4]){const [a,b]=Pcond(k,s);if(a*D!==b*A[s-1])throw Error("direct high anchor");anchor++;}
  A.forEach(hash);nr+=A.length;return {A,D};
 }
 for(let k=0;k<=K;k++){
  if(Date.now()-t>65000)return {status:"CAP",rows:k,nr,anchor,elapsed:Date.now()-t};
  bank.push(Prow(k));
 }
 const elapsedBank=Date.now()-t;
 let nb=0,nb0=0,degree=[];
 for(let j=0;j<=K/2;j++){
  if(Date.now()-t>80000)return {status:"MODE_CAP",modes:j,elapsedBank,nr,anchor,elapsed:Date.now()-t};
  const [A,D,N]=bernFromRows(j,bank),d=A.length-1;
  if(A[d]||A[d-1]||A.slice(0,d-1).some(a=>a<0n))return {status:"BERN_NONPASS",j,i:A.slice(0,d-1).findIndex(a=>a<0n),end:[String(A[d-1]),String(A[d])],elapsedBank,nr,anchor,elapsed:Date.now()-t};
  if(A.slice(0,j+2).some(a=>a<=0n)||A.slice(j+2).some(Boolean))throw Error("endpoint mask");
  if(N*A[j+1]*5n*fac[d]*4n**BigInt(j)!==D*48n*BigInt(j+1)*fac[2*j])throw Error("last active coefficient");
  const b=Q(N*A.reduce((a,b)=>a+b,0n),BigInt(d+1)*D);
  if(b[0]<=0n)throw Error('nonpositive total mass');
  const [B0]=B(3,7);
  const cA=ints(2*j+1,i=>{const [q]=B(3+2*i,7);return mul(Q(choose(2*j,i)*(-2n)**BigInt(i)),rat(q,B0));}).reduce(add,Q(0));
  const diff=sub(cA,b);
  if(j===0?diff[0]!==0n:diff[0]<=0n)return {status:"DEFICIT_NONPASS",j,diff:diff.map(String)};
  nb+=A.length;nb0+=2;for(let i=0;i<A.length;i++){modeH=trim(1009n*modeH+A[i]);modeH2=trim2(1013n*modeH2+A[i]);}
  if([0,1,10,25,50].includes(j))degree.push([j,d,String(diff[0]).length,String(diff[1]).length]);
  modes.push([A.map(String),String(D),String(N),diff.map(String)]);
 }
 return {status:"PASS",rows:K+1,nr,anchor,elapsedBank,elapsed:Date.now()-t,nb,nb0,modeCount:modes.length,degree,mellinChecksums:[String(H),String(H2)],modeChecksums:[String(modeH),String(modeH2)],modes};
}

})();
const {modes,...summary}=result;console.log(JSON.stringify(summary));if(modes)console.log(JSON.stringify(modes.map(([b],j)=>[j,b.length,b.findIndex(x=>x==="0"),b.filter(x=>x==="0").length])));if(summary.status!=="PASS")process.exitCode=2;
