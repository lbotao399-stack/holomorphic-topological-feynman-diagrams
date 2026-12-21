const F=(a,b,g)=>[a*b,a*g,-b*g,a,b,g].map(v=>v===1?"N":"D").join(",");
const rows=[];
for(const a of [-1,1])for(const b of [-1,1])for(const g of [-1,1]) rows.push({a,b,g,core:F(a,b,g),sign:a*b});
if(new Set(rows.map(x=>x.core)).size!==8)throw Error("not eight cores");
// For 0≤z≤1/4 the numerator is ≤1. On z≥1/4 differentiation
// gives derivative proportional to 15/2−10z, maximized at z=3/4.
// (1+3/4)^7 > 2² proves the maximum normalized magnitude below one.
if(7n**7n<=4n**8n)throw Error("joint normalized inequality");
const margin=(999n*125n*157n-1003n*384n*50n)*64n-1000n*125n*157n;
if(margin<=0n)throw Error("linear mixed margin");
console.log(JSON.stringify({cores:rows,linearMarginNumerator:String(margin)}));
