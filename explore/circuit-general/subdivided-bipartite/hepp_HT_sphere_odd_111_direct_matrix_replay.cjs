// Explicit matrix/phase replay for spherical odd (1,1,1) bulk.
const assert=(b,msg)=>{if(!b) throw Error(msg)};
const near=(a,b,msg)=>assert(Math.abs(a-b)<3e-11*Math.max(1,Math.abs(a),Math.abs(b)),msg+": "+a+" versus "+b);
const ellMax=5;
const basis=Array.from({length:(ellMax+1)**2},(_,i)=>{const l=Math.floor(Math.sqrt(i));return [l,i-l*l-l]});
const idx=(l,m)=>l*l+l+m, N=basis.length;
const zeros=()=>Array.from({length:N},()=>Array(N).fill(0));
const diag=f=>{let a=zeros();basis.forEach(([l,m],i)=>a[i][i]=f(l,m));return a};
const linear=(A,B,c,d)=>A.map((r,i)=>r.map((x,j)=>c*x+d*B[i][j]));
const mm=(A,B)=>{let C=zeros();for(let i=0;i<N;i++)for(let k=0;k<N;k++)if(A[i][k])for(let j=0;j<N;j++)C[i][j]+=A[i][k]*B[k][j];return C};
const product=(...A)=>A.reduce(mm);
const trace=A=>A.reduce((s,r,i)=>s+r[i],0);
const block=(A,l)=>A.slice(l*l,(l+1)**2).reduce((s,r,i)=>s+r[l*l+i],0);
const projection=l=>diag(k=>+(k===l));
const J=diag((_,m)=>m), D=diag(l=>Math.sqrt(l*(l+1))), P=diag(l=>+(l>0));
const Jplus=zeros(), Jminus=zeros();
basis.forEach(([l,m],i)=>{if(m<l){const k=idx(l,m+1),b=Math.sqrt((l-m)*(l+m+1));Jplus[k][i]=b;Jminus[i][k]=b}});
const coordinates=form=>{
  let Z=zeros();
  for(const [l,m] of basis){
    if(l>=1&&form)Z[idx(l,m)][idx(l,m)]=-m/(l*(l+1));
    if(l<ellMax&&(!form||l>0)){
      let j=l+1,b=Math.sqrt((j*j-m*m)/(4*j*j-1));
      if(form)b*=Math.sqrt(1-1/(j*j));
      Z[idx(l,m)][idx(j,m)]=Z[idx(j,m)][idx(l,m)]=b;
    }
  }
  const C=(J,Z)=>linear(mm(J,Z),mm(Z,J),1,-1);
  const cp=C(Jplus,Z), cm=C(Jminus,Z);
  return [linear(cp,cm,-.5,.5),linear(cp,cm,.5,.5),Z]; // second entry is Y/i
}
const H0=coordinates(false), H1=coordinates(true);
const X=(h)=>linear(mm(D,H0[h]),mm(H1[h],D),1,-1);
const Xadj=h=>linear(mm(H0[h],D),mm(D,H1[h]),1,-1);
for(let l=1;l<ellMax;l++){
 const lo=block(product(H0[0],projection(l-1),H0[1],J),l);
 const hi=block(product(H0[0],projection(l+1),H0[1],J),l);
 near(lo,l*(l+1)/6,"lower adjacent angular trace l="+l);
 near(hi,-l*(l+1)/6,"upper adjacent angular trace l="+l);
 const reverse=block(product(H0[1],projection(l-1),H0[0],J),l);
 near(reverse,-lo,"reverse order l="+l);
 near(H1[2][idx(l,l)][idx(l,l)],-1/(l+1),"form phase l="+l);
}
// Exact algebra checked with finite heat cutoffs, not an extrapolation from truncating m.
let checks=0;
for(const rho of [.7,1.2])for(const [p,q,r,ap,aq] of [[0,1,-1,0,1],[1,0,-1,1,0],[0,-1,1,0,1],[-1,0,1,1,0]]){
 for(let m=-5;m<=5;m++){
  const x=m,y=m+r,z=m-p;
  const w=k=>diag(l=>{let a=l*(l+1)+(k/rho)**2;return a?(Math.exp(-a/13)-Math.exp(-9*a))/a:9-1/13});
  const wx=w(x),wy=w(y),wz=w(z), xp=x===0?mm(P,wx):wx;
  const XM=X(2);
  const first=x*z*trace(product(wx,H0[ap],wz,H0[aq],D,wy,XM));
  const second=y*z*trace(product(D,wx,H1[ap],wz,H1[aq],wy,XM));
  const R=trace(product(xp,H0[ap],wz,H0[aq],wy,D,XM));
  const G=trace(product(xp,Xadj(ap),wz,H1[aq],wy,XM))+trace(product(xp,H0[ap],wz,Xadj(aq),wy,XM));
  near(first-second,z*(x-y)*R+z*y*G,"block identity "+[rho,p,q,r,m]);
  // All-l residual formula; top shell simply omits its unavailable upper transition.
  let Ra=0;
  for(let l=1;l<=ellMax;l++){
   const i=idx(l,0), lo=idx(l-1,0), hi=l<ellMax?idx(l+1,0):null;
   Ra+=l*(l+1)*xp[i][i]*wy[i][i]*(wz[lo][lo]-(hi===null?0:wz[hi][hi]))/6;
  }
  near(R,(ap===0?1:-1)*Ra,"odd residual "+[rho,p,q,r,m]);
  checks++;
 }
}
// Independent BigInt integral interval for the limiting scalar odd series.
const SCALE=10n**13n, NN=512n, M=128;
let lo=SCALE/2n,hi=SCALE/2n;
for(let m=-M;m<=M;m++)if(m!==0&&m!==1){
 const mm=BigInt(m), A=mm*mm,B=(mm-1n)**2n;
 for(let k=0n;k<NN;k++){
  let l=B*NN+(A-B)*k,u=l+(A-B);
  if(l>u)[l,u]=[u,l];
  const n=(3n*NN*(2n*k+1n)-2n*(3n*k*k+3n*k+1n))*NN*(mm<0n?-mm:mm)*SCALE;
  const d=6n*NN**3n*A;
  const lower=n/(d*u), upper=(n+d*l-1n)/(d*l);
  if(mm>0n){lo+=lower;hi+=upper}else{lo-=upper;hi-=lower}
 }
}
const tail=(SCALE+2n*BigInt(M*M)-1n)/(2n*BigInt(M*M));
lo-=tail;hi+=tail;
assert(lo>0n,"strict interval");
const report={matrixChecks:checks,ellMax,integral:{lo:String(lo),hi:String(hi),scale:String(SCALE),tail:String(tail)},orientation:"D=(∂θ+i cscθ∂φ) radial; Y matrix divided by i"};
if(typeof console!=="undefined") console.log(JSON.stringify(report));
