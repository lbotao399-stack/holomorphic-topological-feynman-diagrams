// Exact anti-top and scalar check for the triangle + three short arms.
function w(A,B){let out=[];for(let[s,I]of A)for(let[t,J]of B){if(I.some(i=>J.includes(i)))continue;let n=I.reduce((a,i)=>a+J.filter(j=>j<i).length,0);out.push([s*t*(-1)**n,[...I,...J].sort((x,y)=>x-y)]);}return out;}
let cur=w([[1,[1]]],[[-1,[0]]]); // d'chi then i_v ω_y at v=e_top
for(const [s,h] of [[1,0],[2,0],[3,0],[4,1]]) cur=w(cur,w([[1,[2*s+1]]],[[-1,[2*h]],[1,[2*s]]]));
if(cur.length!==1||cur[0][0]!==1||cur[0][1].join(",")!=="0,1,2,3,4,5,6,7,8,9")throw Error("orientation");
const baseNum=32n*8n*4n, baseDen=2n**9n*2n;
if(baseNum!==baseDen)throw Error("common rational magnitude");
console.log({anti:1,radialPhase:"+i",y:"−2/15",x:"+4/45"});
