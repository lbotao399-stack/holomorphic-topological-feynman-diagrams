// Cold fixed-point certificate for the all-radius odd torus coefficient at rho=1.
// No floating-point arithmetic is used for the final interval.
const M=64, L=128, S=10n**18n;
const z=x=>BigInt(x), ceil=(a,b)=>(a+b-1n)/b;
let lo=0n, count=0n;
for(let m=1;m<=M;m++){
 const m2=m*m, cm=(m-1)**2, cp=(m+1)**2;
 for(let u=-L;u<=L;u++)for(let v=-L;v<u;v++){
   const r=u*u+v*v, A=(u+1)**2+(v+1)**2+m2;
   const B=u*u+(v+1)**2+m2, Bp=(u+1)**2+v*v+m2;
   const den=z(A)*z(B)*z(Bp)*z(r+cm)*z(r+cp);
   lo+=(2n*z(m2*(u-v)**2)*S)/den;
   count++;
 }
}
// m tail, full spatial lattice: 2700 sum_(m>M)(m-1)^(-4).
const tm=ceil(900n*S,z(M-1)**3n);
// spatial tail for m<=M: 32768 sum m^2 sum_(s>L)s^(-7).
const sumM=z(M)*z(M+1)*z(2*M+1)/6n;
const ts=ceil(32768n*sumM*S,6n*z(L)**6n);
const hi=lo+count+tm+ts;
// Cold check of unsymmetrized/reflected route sum on small symmetric boxes.
let check=0;
for(const rho of [.4,1,2.7])for(const m of [-5,-2,-1,1,2,5]){
 let raw=0, folded=0, aa=(m/rho)**2,bb=((m-1)/rho)**2;
 for(let u=-7;u<=7;u++)for(let v=-7;v<=7;v++){
  if(u===v)continue;
  let A=(u+1)**2+(v+1)**2+aa, C=u*u+v*v+bb;
  let B=u*u+(v+1)**2+aa, Bp=(u+1)**2+v*v+aa;
  raw+=(v-u)/(A*C*B);
  folded-=(u-v)**2/(A*C*B*Bp);
 }
 if(Math.abs(raw-folded)>1e-13*Math.max(1,Math.abs(raw),Math.abs(folded)))throw Error("route "+rho+" "+m);
 check++;
}
if(lo<=0n)throw Error("failed sign");
const report={rho:1,M,L,count:String(count),lower:String(lo),upper:String(hi),scale:String(S),circleTail:String(tm),spatialTail:String(ts),coldSignedRouteChecks:check};
if(typeof console!=="undefined") console.log(JSON.stringify(report));
