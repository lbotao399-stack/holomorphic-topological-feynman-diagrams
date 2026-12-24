function runStress(){
const N=8, G=(a,b)=>b?G(b,a%b):a<0n?-a:a;
function Q(n,d=1n){n=BigInt(n);d=BigInt(d);if(d===0n)throw Error("zero");let g=G(n,d)*(d<0n?-1n:1n);return [n/g,d/g]}
const zz=Q(0),oo=Q(1),add=(a,b)=>Q(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>Q(a[0]*b[0],a[1]*b[1]),div=(a,b)=>Q(a[0]*b[1],a[1]*b[0]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),is0=a=>a[0]===0n;
const c=n=>[Q(n),...Array(N-1).fill(zz)],z=c(0),o=c(1),t=[oo,oo,...Array(N-2).fill(zz)];
const A=(a,b)=>a.map((x,i)=>add(x,b[i])),S=(a,b)=>a.map((x,i)=>sub(x,b[i]));function M(a,b){return Array.from({length:N},(_,i)=>Array.from({length:i+1},(_,j)=>mul(a[j],b[i-j])).reduce(add,zz));}
function inv(a){const out=[div(oo,a[0])];for(let i=1;i<N;i++)out.push(neg(div(Array.from({length:i},(_,j)=>mul(a[i-j],out[j])).reduce(add,zz),a[0])));return out;}
const D=(a,b)=>M(a,inv(b)),dt=a=>a.slice(1).map((x,j)=>mul(x,Q(j+1))).concat([zz]);
const d=M(t,t),d2=M(d,d),AA=A(A(d,M(c(2),t)),c(5)),BB=A(S(d,M(c(2),t)),c(5)),DD=M(AA,BB);
const la=D(A(t,o),AA),lb=D(S(t,o),BB),ld=D(M(M(c(2),t),A(d,c(3))),DD);
const K=t,L=D(M(c(-1),t),M(d,A(d,c(4))));
const w0=D(M(M(c(-1),t),A(A(M(c(3),d2),M(c(12),d)),c(17))),M(c(8),DD)),w1=D(M(t,A(A(M(c(3),d2),M(c(8),d)),c(5))),M(c(8),M(d,DD)));
const C0=D(S(S(c(4),d2),M(c(3),d)),c(4)),C1=D(A(d,c(3)),c(4));
function mat(n){return Array.from({length:n},()=>Array(n).fill(z));}
function elliptic(T,k,l){T[k][k]=T[k+1][k+1]=l;T[k][k+1]=L;T[k+1][k]=K;}
const T=mat(8);elliptic(T,0,la);elliptic(T,2,lb);T[4][4]=la;T[4][2]=M(AA,w0);T[4][3]=M(AA,w1);T[5][5]=lb;T[5][0]=M(BB,w0);T[5][1]=M(BB,w1);T[7][7]=ld;
const l=D(S(o,t),c(4)),r=D(A(o,t),c(4));const C=[M(l,C0),M(l,C1),M(r,C0),M(r,C1),M(c(2),l),M(c(2),r),D(S(d,o),c(2)),D(c(-1),c(2))];
const U=mat(7);elliptic(U,0,ld);elliptic(U,2,z);U[4][0]=w0;U[4][1]=w1;U[5][5]=la;U[6][6]=lb;
const W=[z,z,D(C0,c(2)),D(C1,c(2)),o,D(S(c(-1),inv(t)),c(4)),D(A(c(-1),inv(t)),c(4))];
function cyclic(c,Mx){let out=[];for(let j=0;j<Mx.length;j++){out.push(c.map(a=>a[0]));c=c.map((f,i)=>Mx.reduce((s,row,k)=>A(s,M(c[k],row[i])),dt(f)));}return out;}
function det(a){let d=oo;for(let j=0;j<a.length;j++){let k=a.findIndex((r,i)=>i>=j&&!is0(r[j]));if(k<0)return zz;if(k!==j){[a[k],a[j]]=[a[j],a[k]];d=neg(d);}d=mul(d,a[j][j]);for(let i=j+1;i<a.length;i++){let x=div(a[i][j],a[j][j]);for(let l=j;l<a.length;l++)a[i][l]=sub(a[i][l],mul(x,a[j][l]));}}return d;}
const A8=cyclic(C,T),A7=cyclic(W,U), d8=det(A8.map(r=>r.slice())),d7=det(A7.map(r=>r.slice()));
if(d8[0]!==-45861188536096677n || d8[1]!==34359738368000000000n || d7[0]!==8126052335451n || d7[1]!==17179869184000000n)throw Error("cyclic determinant mismatch");
return {d8:d8.map(String),d7:d7.map(String),M8_at1:A8.map(r=>r.map(q=>q.map(String).join("/"))),M7_at1:A7.map(r=>r.map(q=>q.map(String).join("/")))};
}
const r=runStress(); console.log(JSON.stringify({d8:r.d8,d7:r.d7}));
