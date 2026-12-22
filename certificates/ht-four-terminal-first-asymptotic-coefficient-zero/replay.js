
const gcd=(a,b)=>b?gcd(b,a%b):(a<0n?-a:a);
const Q=(a,b=1)=>{a=BigInt(a);b=BigInt(b);const g=gcd(a,b);return[a/g,b/g]};
const A=(a,b)=>Q(a[0]*b[1]+b[0]*a[1],a[1]*b[1]), M=(a,b)=>Q(a[0]*b[0],a[1]*b[1]);
const D=(a,b)=>A(a,[-b[0],b[1]]), pow=(a,n)=>Q(a[0]**BigInt(n),a[1]**BigInt(n));
const choose=(n,k)=>{let v=1n;for(let i=1;i<=k;i++)v=v*BigInt(n-i+1)/BigInt(i);return v;};
const assert=(t)=>{if(!t)throw Error("exact check failed");};
const an=[[2,0,16],[2,1,-16],[1,2,-12],[1,3,12],[1,1,-36],[1,2,36],[1,0,-24],[1,1,24],[0,3,7],[0,4,-7],[0,2,21],[0,3,-21],[0,1,21],[0,2,-21],[0,0,7],[0,1,-7]];
const bn=[[2,3,-24],[2,2,-40],[2,1,16],[1,4,14],[1,3,46],[1,2,34],[1,1,2],[0,4,-7],[0,3,-20],[0,2,-18],[0,1,-4],[0,0,1]];
const PP=[...an.map(([i,j,c])=>[i,j,0,c]),...bn.map(([i,j,c])=>[i,j,1,c])]; const der=[];
function add(i,j,k,c){if(c)der.push([i,j,k,c],[i+1,j,k,-c]);}
for(const [i,j,k,c] of PP){if(j){add(i,j-1,k,2*j*c);add(i,j,k,2*j*c)}if(i)add(i,j,k,2*i*c);}
for(const [i,j,c] of bn)der.push([i,j,0,c],[i,j,1,-2*c],[i+1,j,2,c]);
function bernUpper(box){
 const H=new Map, ix=(a,b,c)=>[a,b,c].join(",");
 const w=box.map(([lo,hi])=>D(hi,lo));
 for(const [i,j,k,c] of der)for(let a=0;a<=i;a++)for(let b=0;b<=j;b++)for(let z=0;z<=k;z++){
  const pw=[i,j,k],ex=[a,b,z];let q=Q(c);
  for(let d=0;d<3;d++)q=M(q,M(Q(choose(pw[d],ex[d])),M(pow(box[d][0],pw[d]-ex[d]),pow(w[d],ex[d]))));
  const u=ix(a,b,z);H.set(u,A(H.get(u)??Q(0),q));
 }
 let up=Q(-10000);
 for(let a=0;a<=3;a++)for(let b=0;b<=4;b++)for(let c=0;c<=2;c++){
  let q=Q(0);
  for(let i=0;i<=a;i++)for(let j=0;j<=b;j++)for(let k=0;k<=c;k++)q=A(q,M(H.get(ix(i,j,k))??Q(0),M(Q(choose(a,i),choose(3,i)),M(Q(choose(b,j),choose(4,j)),Q(choose(c,k),choose(2,k))))));
  if(D(q,up)[0]>0n)up=q;
 }return up;
}
const expect=["-133862659/648000","-93958957/648000","-10478323/108000","-19749323/324000","-181985/5184","-3840473/216000","-1180393/162000","-1204241/648000","-4877/216000"];
for(let i=0;i<9;i++){
 const top=bernUpper([[Q(i,10),Q(i+1,10)],[Q(5,6),Q(1)],[Q(1,2),Q(3,4)]]);
 assert(top[0]<0n&&top.join("/")===expect[i]); console.log("q decile",i,top.join("/"));
}
let den=Q(0),num=Q(0),mu=Q(1),pn=Q(1);
for(let n=0;n<=64;n++){const next=M(mu,Q(2*n+1,2*n+2));den=A(den,M(M(mu,mu),pn));num=A(num,M(M(mu,next),pn));mu=next;pn=M(pn,Q(9,10));}
assert(D(M(Q(3,4),den),A(num,M(Q(10),pn)))[0]>0n);
assert(D(Q(9,11),Q(78696264,100000000))[0]>0n);
console.log("exact mean envelope and first-crossing comparison passed");
