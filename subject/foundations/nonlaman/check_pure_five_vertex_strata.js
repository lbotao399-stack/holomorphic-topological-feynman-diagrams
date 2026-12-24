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
function assert(x, message) { if(!x)throw Error(message); }

function DD(a,b){return a[0]*b[1]-a[1]*b[0];}
function mm(a,b){return [a[0]-b[0],a[1]-b[1]];}
function pureAngular(E,X,intern){
 return E.map(([a,b])=>{
  const q=mm(X[a],X[b]),v=intern.map(j=>BigInt(+(a===j)- +(b===j)));
  return [...v.map(t=>q[1]*t),...v.map(t=>-q[0]*t)];
 });
}
let p1=0,p2=0,p3=0,p4=0;
for(let k=1n;k<=100n;k++){
 const Z=[[k%7n+1n,k%11n+2n],[k%13n+3n,(3n*k)%17n+1n],[(7n*k)%19n+1n,(3n*k)%23n+2n],
       [(5n*k)%29n+2n,(11n*k)%31n+3n],[0n,0n]];
 const path=det(pureAngular([[0,1],[1,4]],Z,[1]));
 assert(-path===DD(Z[0],Z[1]),"one holomorphic path orientation");p1++;
 const K=det(pureAngular([[0,1],[1,4],[0,2],[2,4],[1,3],[3,2]],Z,[1,2,3]));
 assert(-K===-DD(Z[0],Z[1])*DD(Z[0],Z[2])*DD(mm(Z[1],Z[2]),mm(Z[3],Z[2])),"pure coupled orientation");p2++;
 const F=det(pureAngular([[0,2],[2,4],[1,2],[1,4]],Z,[1,2]));
 assert(F===DD(Z[0],Z[2])*DD(Z[1],Z[2]),"pure mixed theta angular cofactor");p3++;
 const g=det(pureAngular([[0,1],[1,3],[0,2],[2,3],[1,2],[3,4]],Z,[1,2,3]));
 const X=mm(Z[0],Z[3]),A=mm(Z[1],Z[3]),B=mm(Z[2],Z[3]);
 const D=DD(X,A),E=DD(X,B),H=DD(A,B);
 assert(-g===DD(Z[0],Z[3])*(E-D-H)*(-H),"pure low/low pendant orientation");p4++;
}
console.log("Pure holo held-time orientation:",[p1,p2,p3,p4],"exact determinants (path, coupled K2,3, mixed theta, pendant).");
