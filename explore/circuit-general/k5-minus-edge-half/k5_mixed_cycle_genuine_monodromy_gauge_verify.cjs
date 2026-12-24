function checkInfinity(){
const Z=[0n],O=[1n],x=[0n,1n];const tr=a=>{while(a.length>1&&!a.at(-1))a.pop();return a},p0=a=>a.length===1&&!a[0],C=n=>[BigInt(n)];
const A=(a,b)=>tr(Array.from({length:Math.max(a.length,b.length)},(_,i)=>(a[i]??0n)+(b[i]??0n))),S=(a,b)=>A(a,b.map(x=>-x)),M=(a,b)=>{let r=Array(a.length+b.length-1).fill(0n);a.forEach((u,i)=>b.forEach((v,j)=>r[i+j]+=u*v));return tr(r);},dd=a=>a.length===1?Z:a.slice(1).map((v,i)=>v*BigInt(i+1));
const p=(...a)=>a.reduce(M,O),F=(a,b=O)=>[a,b],a=(x,y)=>F(A(M(x[0],y[1]),M(y[0],x[1])),M(x[1],y[1])),m=(x,y)=>F(M(x[0],y[0]),M(x[1],y[1])),n=x=>F(x[0].map(v=>-v),x[1]),s=(x,y)=>a(x,n(y)),d=y=>F(S(M(dd(y[0]),y[1]),M(y[0],dd(y[1]))),M(y[1],y[1])),eq=(x,y)=>{if(!p0(s(x,y)[0]))throw Error("residual mismatch")};
const qa=[1n,2n,5n],qb=[1n,-2n,5n],D=M(qa,qb),J=F(O,[1n,0n,4n]),La=F([1n,1n],qa),Lb=F([1n,-1n],qb), Ld=F([2n,0n,6n],D);
for(const [Q,L,Lo,pow] of [[qa,La,Lb,4],[qb,Lb,La,4],[O,F(Z),Ld,2]]){
 const c=[F(M(Q,[3n,0n,12n,0n,17n]),M(C(8),D)),F(M(Q,[-3n,0n,-8n,0n,-5n]),M(C(8),D))];
 const A=[ [n(Lo),J], [F(C(-1)),s(F(C(2)),Lo)] ];
 const b=s(F(C(pow)),L),u=[F(Q,C(8)),F(Q.map(a=>-a),C(8))];
 const res=u.map((y,j)=>a(s(a(m(F(x),d(y)),a(m(u[0],A[0][j]),m(u[1],A[1][j]))),m(b,y)),c[j]));
 eq(res[0],F(M(Q,[0n,0n,0n,0n,-1n]),D));
 eq(res[1],F(M(Q,[0n,0n,0n,0n,3n,0n,-5n]),p(C(2),D,[1n,0n,4n])));
}
return "three exact infinity gauge identities verified";
}
console.log(checkInfinity());
