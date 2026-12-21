// Independent rational scalar and basis wedge checks for the theta223 ordered period.
function mul(a,b){let z=[];for(let [c,I]of a)for(let[d,J]of b){if(I.some(i=>J.includes(i)))continue;let inv=I.reduce((s,i)=>s+J.filter(j=>j<i).length,0);z.push([c*d*(-1)**inv,[...I,...J].sort((x,y)=>x-y)]);}return z;}
const W=(...I)=>[[1,I]];
const A=[[1,[0]],[-1,[3]]],B=[[1,[1]],[-1,[4]]]; // Y1−A1,Y2−A2
const iso=mul(W(4,5),mul(A,B)).filter(([,I])=>[3,4,5].every(i=>I.includes(i)));
if(JSON.stringify(iso)!==JSON.stringify([[1,[1,3,4,5]]]))throw Error("hub-first order must be +Y2 omega_a, equivalent to −omega_a Y2");
if(mul([[-1,[1]]],W(0))[0][0]!==1)throw Error("hub exterior");
let num=1024n*3n**7n*8n**2n*32n*8n;
let den=4n**7n*9n**2n*27n*8n*15n;
if(15n*num!==128n*den)throw Error("normalization");
console.log("basis wedge and period rational coefficient 128/15 verified");