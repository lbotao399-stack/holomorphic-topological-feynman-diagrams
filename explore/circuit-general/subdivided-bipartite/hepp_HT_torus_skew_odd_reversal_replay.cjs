// Rational fixed-point certificate for a negative skew-torus odd response.
const M=32,U=400,V=64,S=10n**17n;
const ceil=(a,b)=>(a+b-1n)/b;
const gram=(u,v)=>9*u*u+60*u*v+400*v*v; // q is numerator / 400
const factor=400n**4n*S;
let lo=0n, hi=0n, count=0n;
for(let m=1;m<=M;m++){
 const k=400*m*m,n=400*(m-1)**2,p=400*(m+1)**2;
 for(let u=-U;u<=U;u++)for(let v=-V;v<=V;v++){
  if(u===v)continue;
  const c=gram(u,v), a=gram(u+1,v+1)+k,b=gram(u,v+1)+k;
  const den=BigInt(a)*BigInt(b)*BigInt(c+n)*BigInt(c+p);
  const num=BigInt(m*m*Math.abs(u-v))*factor;
  const x=num/den,y=ceil(num,den);
  if(u>v){lo+=x;hi+=y}else{lo-=y;hi-=x}
  count++;
 }
}
const circTail=ceil(50n*S,BigInt(M-1)**2n), spatTail=ceil(8n*S,25n);
const totalLo=lo-circTail-spatTail,totalHi=hi+circTail+spatTail;
if(totalHi>=0n)throw Error("failed strict negative interval");
const report={rho:1,gramNumerators:[9,30,400],gramDenominator:400,prefactor:"3 sqrt(3)/40 (>0)",M,U,V,count:String(count),scale:String(S),finiteLower:String(lo),finiteUpper:String(hi),circleTail:String(circTail),spatialTail:String(spatTail),rawLower:String(totalLo),rawUpper:String(totalHi)};
if(typeof console!=="undefined") console.log(JSON.stringify(report));