// Independent fixed-point enclosure of the large-radius limit for skew reversal Gram.
const U=200,V=32,R=20000000000n,S=1000000000000n;
const T=R/20n;
const ceil=(a,b)=>(a+b-1n)/b;
function isqrt(n){
 if(n===0n)return 0n;
 let x=1n<<BigInt(Math.ceil(n.toString(2).length/2));
 for(;;){let y=(x+n/x)>>1n;if(y>=x)return x;x=y;}
}
const rootCache=new Map();
function root(n){
 let k=rootCache.get(n);
 if(k)return k;
 let d=BigInt(n)*T*T,a=isqrt(d);k=[a,a*a===d?a:a+1n];
 rootCache.set(n,k);return k;
}
const q=(u,v)=>9*u*u+60*u*v+400*v*v;
function rat(a,b,c){
 return [(a+b+2n*c)*R**5n*S,4n*c*(a+b)*(a+c)**2n*(b+c)**2n];
}
let lo=0n,hi=0n,count=0;
for(let u=-U;u<=U;u++)for(let v=-V;v<=V;v++){
 if(u===v)continue;
 const [a0,a1]=root(q(u+1,v+1)),[b0,b1]=root(q(u,v+1)),[c0,c1]=root(q(u,v));
 const [ln,ld]=rat(a1,b1,c1),[un,ud]=rat(a0,b0,c0);
 const w=BigInt(Math.abs(u-v)), l=w*ln/ld,h=ceil(w*un,ud);
 if(u>v){lo+=l;hi+=h}else{lo-=h;hi-=l}
 count++;
}
const tail=S/20n;
if(lo-tail<=0n)throw Error("strict positivity failed");
const report={U,V,count,scale:String(S),finiteLower:String(lo),finiteUpper:String(hi),absoluteTail:String(tail),totalLower:String(lo-tail),totalUpper:String(hi+tail),normalization:"limit of rho D_Q(rho)/(pi sqrt(det Q))"};
if(typeof console!=="undefined")console.log(JSON.stringify(report));
