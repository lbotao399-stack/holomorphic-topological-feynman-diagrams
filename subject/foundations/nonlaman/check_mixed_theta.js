function det(mat) {
  const m=mat.map(r=>r.slice()); let den=1n,sgn=1n; const n=m.length;
  for(let i=0;i<n-1;i++) {
    let k=i; while(k<n&&!m[k][i])k++;
    if(k===n)return 0n;
    if(k!==i){[m[i],m[k]]=[m[k],m[i]];sgn=-sgn;}
    const p=m[i][i];
    for(let j=i+1;j<n;j++)for(let l=i+1;l<n;l++){
      const v=p*m[j][l]-m[j][i]*m[i][l];
      if(v%den)throw Error("nonexact Bareiss division");
      m[j][l]=v/den;
    }
    for(let j=i+1;j<n;j++)m[j][i]=0n;
    den=p;
  }
  return sgn*m[n-1][n-1];
}
function assert(c,m){if(!c)throw Error(m);}

let thetaDet=0;
for(let i=1;i<=100;i++){
 const u=BigInt(1+i%11), z=BigInt(1+(i*2)%17),
       v1=BigInt(1+(i*3)%13), b1=BigInt(1+(i*7)%23),
       v2=BigInt(1+(i*5)%19), b2=BigInt(1+(i*11)%29);
 const m=[[0n,v2-u,0n,2n*(z-b2)],[0n,v2,0n,-2n*b2],
          [v1-v2,v2-v1,2n*(b2-b1),2n*(b1-b2)],[v1,0n,-2n*b1,0n]];
 assert(det(m)===4n*(u*b2-z*v2)*(v1*b2-v2*b1),"mixed theta angular orientation");
 thetaDet++;
}
let tel=0;
for(let k=0n;k<100n;k++){
 const m=2n*k+1n,n=m+2n;
 assert(8n*(k+1n)===n*n-m*m,"theta telescoping summand");
 tel++;
}
console.log("Mixed theta: "+thetaDet+" exact angular determinants and "+tel+" exact telescoping coefficients.");
