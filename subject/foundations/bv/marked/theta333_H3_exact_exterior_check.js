// H=3 equal-arm theta: exact exterior and magnitude audit.
const H=3,m=4,k=2,r=7;
const single=j=>[[1n,[j]]];
const merge=(a,b)=>{let z=new Map;for(let[c,I]of a)for(let[d,J]of b){if(I.some(i=>J.includes(i)))continue;let n=I.reduce((s,i)=>s+J.filter(j=>j<i).length,0),K=[...I,...J].sort((x,y)=>x-y).join(",");z.set(K,(z.get(K)||0n)+(n%2?-1n:1n)*c*d)}return [...z].filter(([,c])=>c).map(([s,c])=>[c,s.split(",").filter(Boolean).map(Number)])};
const contract=(v,dirs)=>dirs.reduce((acc,x,j)=>j===v?acc:merge(acc,x),[[(-1n)**BigInt(v),[]]]);
let cur=single(3);
for(let arm=0;arm<3;arm++){let [u,v]=[0,1,2].filter(j=>j!==arm), A=1+2*arm,B=A+1;
  const dirs=j=>[0,1,2,3].map(i=>single(j*m+i));
  cur=merge(cur,contract(u,dirs(A)));
  cur=merge(cur,contract(v,dirs(B)));
  cur=merge(cur,contract(3,[0,1,2,3].map(i=>[[1n,[i]],[-1n,[A*m+i]],[-1n,[B*m+i]]])));
}
if(cur.length!==1||cur[0][1].length!==m*r)throw Error("not top");
if(cur[0][0]!==1n)throw Error("wrong exterior sign");
const numerator=2n**21n*16n;
const denominator=8n*64n*105n;
if(numerator*105n!==65536n*denominator)throw Error("wrong prefactor");
console.log({topSign:String(cur[0][0]),graph:"V=8,E=9,L=2",realMagnitudeFactor:"65536/105",rawPhaseBeforeRadialIntegral:"+i"});
