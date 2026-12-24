// Exact signed exterior/rational check, H=1 L=4 direct plus four length-two arms.
function mul(A,B){let out=[];for(let [s,I]of A)for(let[t,J]of B){if(I.some(i=>J.includes(i)))continue;let n=I.reduce((a,i)=>a+J.filter(j=>j<i).length,0);out.push([s*t*(-1)**n,[...I,...J].sort((a,b)=>a-b)]);}return out;}
const u=j=>[[1,[j]]];
let w=mul(u(1),[[-1,[0]]]); // top radial differential followed by i_e2 ω_y
for(let j=1;j<=4;j++) w=mul(w,mul(u(2*j+1),[[-1,[0]],[1,[2*j]]])); // i_e1 ω_j then i_e2 ω_(y−j)
if(w.length!==1||w[0][0]!==1||w[0][1].join(",")!=="0,1,2,3,4,5,6,7,8,9")throw Error("wrong exterior");
const num=2n**5n*4n**4n*4n, den=2n**9n*2n**4n*2n*5n;
if(num*5n!==den*2n)throw Error("wrong rational prefactor");
console.log("anti wedge +; real conversion −i; radial integration −; signed prefactor +2i/5");