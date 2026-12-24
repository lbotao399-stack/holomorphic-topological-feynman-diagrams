// Exact independent Wick check for all unit edge precisions; covariance = C/16.
const C=[[5,2,1],[2,4,2],[1,2,5]];
const f=[[1,[5,0]],[-1,[5,1]],[-1,[2,3]],[1,[2,4]]];
const g=[[1,[5,6]],[-1,[5,7]],[-1,[8,3]],[1,[8,4]]];
const zx=[[0],[1]],zw=[[6],[7]];
// Real coordinate indices: x=(0,1,2), y=(3,4,5), w=(6,7,8).
function wick(a){if(!a.length)return 1;let v=0;for(let j=1;j<a.length;j++)if(a[0]%3===a[j]%3)v+=C[a[0]/3|0][a[j]/3|0]*wick(a.slice(1,j).concat(a.slice(j+1)));return v;}
let re=0,im=0;for(let [s,a] of f)for(let[t,b]of g)for(let c of zx)for(let d of zw){let v=s*t*wick([...a,...b,...c,...d]);let p=[...a,...b,...c,...d].filter(i=>i%3===1).length%4;if(p===0)re+=v;if(p===1)im+=v;if(p===2)re-=v;if(p===3)im-=v;}
if(re!==256||im!==0)throw Error(JSON.stringify({re,im}));
console.log({wickNumerator:re,denominator:4*16**3,expectation:"1/64"});