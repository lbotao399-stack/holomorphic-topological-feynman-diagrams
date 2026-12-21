// Uniform long-circle exterior thresholds along the shape path, exact rational radicals.
const N=10000,U=200,V=32,R=20000000000n,T=R/20n,S=10n**12n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}}
const elements=[];
for(let u=-U;u<=U;u++)for(let v=-V;v<=V;v++)if(u!==v){
 const q=(x,y)=>[BigInt(N*(9*x*x+60*x*y+400*y*y)),BigInt(391*x*x)];
 elements.push([q(u+1,v+1),q(u,v+1),q(u,v),BigInt(u-v)]);
}
const points=new Map(),Dn=400n*BigInt(N);
function get(i){
 if(points.has(i))return points.get(i);
 const idx=BigInt(i),roots=new Map();
 function root(n){if(roots.has(n))return roots.get(n);const K=n*T*T,l=isqrt(K/BigInt(N)),r=[l,l*l*BigInt(N)===K?l:l+1n];roots.set(n,r);return r}
 let H=S/40n,J=S/1000n,K=S/20000n,pos=0n,neg=0n;
 for(const [[a0,a1],[b0,b1],[c0,c1],w] of elements){
  const A=a0+a1*idx,B=b0+b1*idx,C=c0+c1*idx,abs=w<0n?-w:w;
  let d=(A>B?A:B)*C*C;
  if(B>0n&&4n*A*B*C>d)d=4n*A*B*C;
  const ms=abs*(B?2n:1n)*Dn**3n*S;H+=ceil(ms,d);K+=ceil(Dn*ms,C*d);
  const [al,au]=root(A),[bl,bu]=root(B),[cl,cu]=root(C);
  function r(a,b,c){return [abs*(a+b+2n*c)*R**5n*S,4n*c*(a+b)*(a+c)**2n*(b+c)**2n]}
  const [nh,dh]=r(al,bl,cl);J+=ceil(22n*Dn*nh,7n*C*dh);
  if(w>0n){const [n,d]=r(au,bu,cu);pos+=n/d;}else neg+=ceil(nh,dh);
 }
 const out={H,J,K,pos,neg};points.set(i,out);return out;
}
function certify(lo,hi,rho){
 const cells=[];
 function cover(i,j){
  const l=get(i),r=get(j),r0=BigInt(rho),a=9n*BigInt(N)+391n*BigInt(i);
  const B=ceil(Dn*S,a);
  const quad=ceil(l.H+B,2n*r0)+ceil(3n*l.J,r0*r0)+ceil(3n*(l.K+B),2n*r0**3n);
  const main=r.pos-l.neg-S/20n;
  const g=BigInt(314n)*main/100n-quad;
  const massOk=9n*a*r0*r0>=100n*Dn; // h^2/C_min <= .1 via C_min >= .9 a
  if(g>0n&&massOk){cells.push({lo:i,hi:j,gap:String(g)});return}
  if(j-i<=1)throw Error("unresolved "+[i,j,rho,g,massOk]);
  const k=(i+j)>>1;cover(i,k);cover(k,j);
 }
 cover(lo,hi);
 return {lo,hi,rho,cells,worst:cells.reduce((a,b)=>BigInt(a.gap)<BigInt(b.gap)?a:b)};
}
const report={scale:String(S),N,U,V,bands:[[0,300,26],[300,1000,18],[1000,3000,11],[3000,5000,7],[5000,10000,6]].map(([a,b,r])=>certify(a,b,r))};
if(typeof console!=="undefined")console.log(JSON.stringify(report));