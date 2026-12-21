// Prefix: immutable exact T1 scorer through interpInteger, before file-source wrapper.
const MASK_E=1<<E;
const eligibleJet=(s,k)=>k+2*s<=8&&Math.max(0,s+k-1)<=6;
const empty=(n)=>Array(n).fill(0n);
const sgn=(s)=>s%2?-1n:1n;
function driftJets(X,powers) {
 const {a,d,k0,k1,h}=deleteData(X), A5=a**5n;
 const alpha=h.map((x,i)=>x+BigInt(flow[i])*a), hprime=h.map((x,i)=>BigInt(flow[i])*d);
 const H=Array(65536);H[0]=[[1n],[0n]];
 // No distinguished return in these masks. Factor b out of each mixed selection.
 function mark(mask) {
  if(H[mask])return H[mask];
  if(mask&MASK_E)throw 'mark input includes excluded return';
  const bit=mask&-mask,i=31-Math.clz32(bit),r=mask^bit,m=pop[mask];
  const L=empty(m+1),D=empty(m+1),[U,V]=mark(r);
  for(let j=0;j<m;j++){L[j+1]=-h[i]*U[j];D[j+1]=-h[i]*V[j]}
  for(let q=r;q;q&=q-1){
   const b=q&-q,j=31-Math.clz32(b),[U,V]=mark(r^b),p=k0[i][j],t=k1[i][j];
   for(let k=0;k<U.length;k++){L[k]+=p*U[k];D[k]+=p*V[k]+t*U[k]}
  }
  return H[mask]=[L,D];
 }
 const E0=Array.from({length:5},()=>empty(9)),E1=Array.from({length:5},()=>empty(9)), max=Math.max(...powers);
 for(const [curr,sg,mask] of signedMin) {
  const F=empty(max+1),D=empty(max+1);F[0]=1n;let l=0;
  for(const i of curr)if(i!==E) {
   for(let k=Math.min(++l,max);k>=0;k--){
    let u=k?F[k-1]:0n,v=k?D[k-1]:0n;
    D[k]=alpha[i]*D[k]+hprime[i]*F[k]-h[i]*v;F[k]=alpha[i]*F[k]-h[i]*u;
   }
  }
  if(mask&MASK_E){
   const r=mask^MASK_E,[M,N]=mark(r),L=empty(9);
   for(let q=r;q;q&=q-1) {
    const b=q&-q,j=31-Math.clz32(b),[W]=mark(r^b);
    for(let s=0;s<5;s++)if(2*s<W.length)L[2*s]+=h[j]*W[2*s];
   }
   for(let s=0;s<5;s++){
    const u=s?a*M[2*s-1]:0n,v=s?a*N[2*s-1]:0n;
    for(const k of powers)if(eligibleJet(s,k)){
     E0[s][k]+=sg*u*F[k];
     E1[s][k]+=sg*(v*F[k]+u*D[k]+L[2*s]*F[k]);
    }
   }
  }else{
   const [M,N]=mark(mask);
   for(let s=0;s<5;s++)for(const k of powers)if(eligibleJet(s,k)){
    const u=k?a*F[k-1]:0n,v=k?a*D[k-1]:0n;
    E0[s][k]+=sg*M[2*s]*u;
    E1[s][k]+=sg*(M[2*s]*(v+d*F[k])+N[2*s]*u);
   }
  }
 }
 return {a,d,weights:powers.map(k=>Array.from({length:5},(_,s)=>{
  const n=s+k-1;if(!eligibleJet(s,k))return [0n,0n];
  const f=-(2n**BigInt(s))*sgn(s);
  const L=E0[s][k],H=E1[s][k];
  // Q=-F and factor (-1)^s from reducing the number of new-new pairs.
  return [exDiv(f*L,A5),exDiv(f*(a*H-5n*d*L),A5*a)];
 }))};
}
function fullRawL(o,b) {
 const {a,d,k0,k1,h}=o,D=a+b*d, P=k0.map((r,i)=>r.map((v,j)=>v+b*k1[i][j]));
 const beta=h.map((x,i)=>i===E?a:-b*x),alp=h.map((x,i)=>i===E?d:x+BigInt(flow[i])*D);
 const memo=Array(65536);memo[0]=[1n];
 function hMark(mask){
  if(memo[mask])return memo[mask];
  const q=mask&-mask,i=31-Math.clz32(q),r=mask^q,m=pop[mask],out=empty(m+1),v=hMark(r);
  for(let k=0;k<v.length;k++)out[k+1]+=beta[i]*v[k];
  for(let p=r;p;p&=p-1){
   const bit=p&-p,j=31-Math.clz32(bit),V=hMark(r^bit),k0=P[i][j];
   for(let k=0;k<V.length;k++)out[k]+=k0*V[k];
  }
  return memo[mask]=out;
 }
 const out=Array.from({length:5},()=>empty(9));
 for(const [src,sg,mask] of signedMin){
  const T=hMark(mask),F=empty(9);F[0]=1n;let n=0;
  for(const i of src)for(let k=++n;k>=0;k--)F[k]=alp[i]*F[k]+(k?beta[i]*F[k-1]:0n);
  for(let s=0;s<5;s++)for(let k=0;k<9;k++)out[s][k]+=sg*T[2*s]*F[k];
 }
 return out.map((T,s)=>T.map(v=>exDiv(-sgn(s)*(2n**BigInt(s))*v,D**5n*b**BigInt(s))));
}
function ev(coeff,x){return coeff.reduceRight((v,u)=>v*x+u,0n)}
function check(X,powers) {
 const o=deleteData(X),J=driftJets(X,powers);
 const raw=Array.from({length:8},(_,i)=>fullRawL(o,BigInt(i+1)));
 for(let i=0;i<powers.length;i++)for(let s=0;s<5;s++){
  const k=powers[i],n=s+k-1,B=interpInteger(raw.slice(0,7).map(v=>v[s][k]));
  if(ev(B,8n)!==raw[7][s][k])throw ['held b8',X,s,k];
  const [v,w]=J.weights[i][s],b0=B[n]??0n,b1=B[n+1]??0n;
  if(v!==b0||w!==b1||B.slice(0,Math.max(0,n)).some(Boolean))throw ['first-two exact jets',X,s,k,v,w,b0,b1];
 }
 // With the exact original T1 r=1 phase, evaluate direct complex-free full signed projection:
 // contracting signed p_k gives - original scorer after multiplying the geometric a alignment.
 for(let b=1n;b<=8n;b++){
  const L=raw[Number(b-1n)],r1=allAt(o,b)[0];
  const pred=L[0].reduce((z,v,k)=>z+(o.a*v+L[1][k])*moment[0][k],0n);
  if(pred!==-r1)throw ['physical r1 normalizing anchor',X,b,pred,r1];
 }
}
const powers=[0,1,2,3,4,5,6,7];
const A=[[1n,1n,1n,1n],[8n,2n,5n,9n],[1000n,1000n,1000n,1000n]];
for(const X of A)check(X,powers);
console.log('Exact two jets, original r=1 physical normalization, and held b=8 agree at three old widths');
const n=Number(process.argv[2]||20),t=Date.now();
for(let j=0;j<n;j++)driftJets([(BigInt(j)%11n),2n,5n,9n],powers);
console.log('milliseconds/node (all eight k)',(Date.now()-t)/n);

