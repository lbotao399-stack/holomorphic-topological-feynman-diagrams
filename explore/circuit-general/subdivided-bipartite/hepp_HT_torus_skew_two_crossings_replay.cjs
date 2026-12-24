// Exact fixed-point enclosures for positive endpoints of the skew sign reversal.
const M=32,S=10n**20n,F=400n**4n*S;
const ceil=(a,b)=>(a+b-1n)/b;
const q=(u,v)=>9*u*u+60*u*v+400*v*v;
function check(a,b,U,V,R){ // rho=a/b; R certified radius of omitted reciprocal cells
 const aa=BigInt(a),bb=BigInt(b);
 let lo=0n,hi=0n,count=0;
 // Carry denominators in units of 1/(400 a²).
 const scale=F*aa**8n;
 const z=x=>BigInt(x);
 for(let m=1;m<=M;m++){let k=400*b*b*m*m,n=400*b*b*(m-1)**2,p=400*b*b*(m+1)**2;for(let u=-U;u<=U;u++)for(let v=-V;v<=V;v++){
  if(u===v)continue;
  const c=a*a*q(u,v),A=a*a*q(u+1,v+1)+k,B=a*a*q(u,v+1)+k;
  const den=z(A)*z(B)*z(c+n)*z(c+p);
  const num=z(m*m*Math.abs(u-v))*scale;
  const l=num/den,h=ceil(num,den);
  if(u>v){lo+=l;hi+=h}else{lo-=h;hi-=l}
  count++;
 }}
 const circle=ceil(50n*aa**5n*S,bb**5n*BigInt(M-1)**2n);
 const sumM=BigInt(M*(M+1)*(2*M+1)/6);
 const spatial=ceil(160n*sumM*S,BigInt(R)**5n);
 const low=lo-circle-spatial,high=hi+circle+spatial;
 if(low<=0n)throw Error("failed strict sign at "+a+"/"+b);
 return {rho:a+"/"+b,M,U,V,R,count,scale:String(S),finiteLower:String(lo),finiteUpper:String(hi),circleTail:String(circle),spatialTail:String(spatial),rawLower:String(low),rawUpper:String(high)}
}
const report=[check(1,3,900,144,95),check(2,1,400,64,40)];
if(typeof console!=="undefined")console.log(JSON.stringify(report));