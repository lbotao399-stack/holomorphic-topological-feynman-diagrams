// Independent integer exterior and exact rational coefficient checks, direct-first K_{2,L}+hub.
function wedge(A,B){let out=[];for(let[s,I]of A)for(let[t,J]of B){if(I.some(i=>J.includes(i)))continue;let n=I.reduce((a,i)=>a+J.filter(j=>j<i).length,0);out.push([s*t*(-1)**n,[...I,...J].sort((x,y)=>x-y)]);}return out;}
const u=j=>[[1,[j]]];
for(let L of [2,4,6]){
  let cur=wedge(u(1),[[-1,[0]]]); // du_y before i_(e_top)ω_y
  for(let j=1;j<=L;j++)cur=wedge(cur,wedge(u(2*j+1),[[-1,[0]],[1,[2*j]]]));
  if(cur.length!==1||cur[0][0]!==1||cur[0][1].join(",")!==Array.from({length:2*(L+1)},(_,i)=>i).join(","))throw Error("anti top mismatch");
  // magnitude: real block * primitive gamma factors * short moment * top factors * sphere.
  let l=BigInt(L),num=2n**(l+1n)*4n**l*4n,den=2n**(2n*l+1n)*2n**l*2n*(l+1n);
  if((l+1n)*num!==2n*den)throw Error("wrong rational factor");
  // Raw phase (-i)^(L+1), then negative radial integral. The two remaining minus signs cancel.
  let phase=(L%4===0?"+i":"-i");
  text({L,antiSign:cur[0][0],phase,rational:"2/"+(L+1)});
}
