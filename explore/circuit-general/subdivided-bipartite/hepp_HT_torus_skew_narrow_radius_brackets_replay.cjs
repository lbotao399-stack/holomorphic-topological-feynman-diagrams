// Exact sign brackets with improved inversion-paired cell tails.
const S=10n**22n;
const ceil=(a,b)=>(a+b-1n)/b;
const q=(u,v)=>9*u*u+60*u*v+400*v*v;
function ellipse(R0){
 const L=[];
 for(let u=0;u<=8*R0;u++) for(let v=-2*R0;v<=2*R0;v++){
  if(u===v || (u===0&&v<=0))continue;
  let c=q(u,v);
  if(c>400*R0*R0)continue;
  L.push([q(u+1,v+1),q(u,v+1),q(u-1,v-1),q(u,v-1),c,u-v].map(BigInt));
 }
 return L;
}
function run(a,b,M,R0,L){
 const aa=BigInt(a),bb=BigInt(b),a2=aa*aa,b2=bb*bb;
 const F=(400n*a2)**4n*S;
 let lo=0n,hi=0n,count=0;
 const els=L.map(r=>r.map((x,i)=>i<5?x*a2:x));
 for(let m=1;m<=M;m++){
  const mm=BigInt(m),k=400n*b2*mm*mm,n=400n*b2*(mm-1n)**2n,p=400n*b2*(mm+1n)**2n;
  for(const [a0,b0,a1,b1,c,w] of els){
   const X=(a0+k)*(b0+k),Y=(a1+k)*(b1+k);
   let N=w*(Y-X);
   if(N===0n)continue;
   const positive=N>0n;
   if(!positive)N=-N;
   const den=X*Y*(c+n)*(c+p),nom=N*mm*mm*F;
   const l=nom/den,h=ceil(nom,den);
   if(positive){lo+=l;hi+=h}else{lo-=h;hi-=l}
   count++;
  }
 }
 const R=BigInt(R0-1),sumM=BigInt(M*(M+1)*(2*M+1)/6);
 const circle=ceil(200n*aa**6n*S,3n*bb**6n*BigInt(M-1)**3n);
 const spatial=ceil(600n*sumM*S,R**6n);
 const low=lo-circle-spatial,high=hi+circle+spatial;
 if(low<=0n&&high>=0n)throw Error("sign unresolved at "+a+"/"+b);
 return {rho:a+"/"+b,M,R0,R:Number(R),reps:L.length,count,scale:String(S),finiteLower:String(lo),finiteUpper:String(hi),circleTail:String(circle),spatialTail:String(spatial),rawLower:String(low),rawUpper:String(high)};
}
const L1=ellipse(96),L2=ellipse(84);
const report=[run(441,1000,40,96,L1),run(443,1000,40,96,L1),run(1603,1000,80,84,L2),run(1604,1000,80,84,L2)];
if(typeof console!=="undefined")console.log(JSON.stringify(report));