const product=(...xs)=>xs.reduce((r,t)=>[r[0]*t[0],r[1]*t[1]],[1n,1n]);
const sub=(a,b)=>[a[0]*b[1]-a[1]*b[0],a[1]*b[1]];
const gt=(a,b)=>a[0]*b[1]>b[0]*a[1];
const narrow=sub([1n,1000n],product([2n,1n],[21276n,5000n],[8n,1000n],[1n,99n]));
const wide=sub([1n,1000n],product([2n,1n],[21n,1000n],[25n,24n],[1n,100n]));
for(const v of [narrow,wide])if(!gt(product(v,[99n,100n],[5n,48n]),[1n,32000n]))throw Error("shifts");
