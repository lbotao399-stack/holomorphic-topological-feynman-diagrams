function determinant(A){
 let sign=1n, previous=1n; A=A.map(row=>row.slice());
 for(let j=0;j<A.length-1;j++){
  let p=j;while(p<A.length&&A[p][j]===0n)p++;
  if(p===A.length)return 0n;
  if(p!==j){[A[p],A[j]]=[A[j],A[p]];sign=-sign;}
  for(let k=j+1;k<A.length;k++)for(let l=j+1;l<A.length;l++){
   let b=A[j][j]*A[k][l]-A[k][j]*A[j][l];
   if(b%previous!==0n)throw Error("nonexact Bareiss division");
   A[k][l]=b/previous;
  }
  previous=A[j][j];
 }
 return sign*A[A.length-1][A.length-1];
}
const sub=(a,b)=>[a[0]-b[0],a[1]-b[1]];
const det2=(a,b)=>a[0]*b[1]-a[1]*b[0];
for(let r=1;r<=8;r++) {
 let m=r+2,zero=m+1, edges=[[0,1],[1,zero],[0,2],[2,zero]];
 for(let j=3;j<=m;j++)edges.push([1,j],[j,2]);
 let nonzero=0;
 for(let k=1;k<=64;k++){
  let Z=Array.from({length:m+1},(_,j)=>[BigInt((k*(j+3)**2+8*j)%211),BigInt((k*(j+4)**3+6*j)%271)]); Z.push([0n,0n]);
  let rows = edges.map(([a,b])=>{
   let z=sub(Z[a],Z[b]),inc=Array.from({length:m},(_,i)=>BigInt(+(a===i+1)- +(b===i+1)));
   return [...inc.map(x=>x*z[1]),...inc.map(x=>-x*z[0])];
  });
  let full=((-1n)**BigInt(m))*determinant(rows);
  let reduced=((-1n)**BigInt(m*(m-1)/2))*det2(Z[0],Z[1])*det2(Z[0],Z[2]);
  for(let j=3;j<=m;j++)reduced*=det2(sub(Z[1],Z[2]),sub(Z[j],Z[2]));
  if(full!==reduced)throw Error("orientation failure "+r+" "+k);
  if(reduced!==0n)nonzero++;
 }
 console.log(r,64,nonzero);
}
