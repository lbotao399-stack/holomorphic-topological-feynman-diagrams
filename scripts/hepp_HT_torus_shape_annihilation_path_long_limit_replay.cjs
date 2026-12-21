// Certify positive continuum long-circle limit on Q(t)=[[(9+391t)/400,3/40],[3/40,1]].
const N=1024,U=200,V=32,R=20000000000n,S=1000000000000n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){if(!n)return 0n;let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}
const elements=[];
for(let u=-U;u<=U;u++)for(let v=-V;v<=V;v++)if(u!==v){
 const q=(x,y)=>[BigInt(N*(9*x*x+60*x*y+400*y*y)),BigInt(391*x*x)];
 elements.push([q(u+1,v+1),q(u,v+1),q(u,v),BigInt(u-v)]);
}
function bounds(i){
 const cache=new Map(),idx=BigInt(i),d=400n*BigInt(N);
 const root=([a,b])=>{const q=a+b*idx;if(cache.has(q))return cache.get(q);
  const n=q*R*R,l=isqrt(n/d),p=[l,l*l*d===n?l:l+1n];cache.set(q,p);return p;};
 let pos=0n,neg=0n;
 for(const [A,B,C,w] of elements){
  const side=w>0n?1:0,a=root(A)[side],b=root(B)[side],c=root(C)[side];
  const n=(a+b+2n*c)*R**5n*S,den=4n*c*(a+b)*(a+c)**2n*(b+c)**2n;
  if(w>0n)pos+=w*n/den;else neg+=ceil(-w*n,den);
 }
 return {pos,neg};
}
const cache=new Map(),cells=[];
function get(i){if(!cache.has(i))cache.set(i,bounds(i));return cache.get(i)}
function cover(a,b){const left=get(a),right=get(b),lower=right.pos-left.neg-S/20n;
 if(lower>0n){cells.push({lo:a,hi:b,lower:String(lower)});return}
 if(b-a<=1)throw Error("unresolved "+a+" "+lower);
 const k=(a+b)>>1;cover(a,k);cover(k,b);}
cover(0,N);
const report={N,U,V,scale:String(S),spatialTail:String(S/20n),worst:cells.reduce((a,b)=>BigInt(a.lower)<BigInt(b.lower)?a:b),cells};
if(typeof console!=="undefined")console.log(JSON.stringify(report));