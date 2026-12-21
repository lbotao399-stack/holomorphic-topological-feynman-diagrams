const fs=require('fs');
const INPUT=JSON.parse(fs.readFileSync(process.argv[2],'utf8'));
const PRIME=Number(process.argv[3]||1000003);
const OUTPUT=console.log;
const P=typeof PRIME!=='undefined'?PRIME:1000003;
const md=x=>((x%P)+P)%P;
const to=s=>Number((BigInt(s)%BigInt(P)+BigInt(P))%BigInt(P));
const [e0,e1]=["-12083172146049004000","-4032083088037004000000"].map(to);
const [u0,u1,u2]=["-20129310376289099889855946995000000000","-36310038766724105487104995998000000000000","-16172755750347909975305049003000000000000000"].map(to);
function pow(a,n){if(n<0)return pow(pow(a,P-2),-n);let r=1;a=md(a);while(n){if(n%2)r=r*a%P;a=a*a%P;n=Math.floor(n/2)}return r}
function inv(x){if(!x)throw "zero inverse";return pow(x,P-2)}
if(!e1||!u2||!md(u1*u1-4*u0*u2))throw "bad reduction for cubic";
const er=md(-e0*inv(e1));
if(!md(u0+u1*er+u2*er%P*er))throw "cubic not squarefree";
const d00=to('1337671338669667'),d11=to('1340345007669667000');
const rows=[];
for(const d of INPUT){
 if(d.P!==P)throw "bad regime";
 const z=d.z,l=md(e0+e1*z),u=md(u0+u1*z+u2*z%P*z),up=md(u1+2*u2*z),q=l*u%P,qp=md(e1*u+l*up);
 if(!q)continue;
 if(d.le!==l||d.UL!==u)throw ['exact geometry normalization',d,l,u];
 const ud=md(d00+d11*z);if(!ud)continue;
 const D=pow(l,15)*pow(u,15)%P*inv(ud)%P,Di=inv(D);
 const BA=md(qp*inv(2)-q*md(15*e1%P*inv(l)+15*up%P*inv(u)-d11*inv(ud)));
 const H=Array.from({length:44},(_,i)=>{const x=pow(z,i);return md(Di*(md(BA*x)+ (i?md(q*i%P*pow(z,i-1)):0)));});
 rows.push(H.concat([1,z,d.F]));
}
if(rows.length<47)throw ['need geometric rows',rows.length];
let r=0;
for(let col=0;col<46;col++){
 let p=r;while(p<rows.length&&!rows[p][col])p++;
 if(p===rows.length)throw ["rank",r,col];
 if(p!==r)[rows[r],rows[p]]=[rows[p],rows[r]];
 const a=inv(rows[r][col]);rows[r]=rows[r].map(x=>x*a%P);
 for(let i=0;i<rows.length;i++)if(i!==r&&rows[i][col]){
  const b=rows[i][col];rows[i]=rows[i].map((x,j)=>md(x-b*rows[r][j]));
 }
 r++;
}
const extras=rows.slice(r);if(extras.some(row=>row.some(x=>x)))throw ['unfit',extras];
OUTPUT({P,nRows:rows.length,rank:r,quotient:[rows[r-2].at(-1),rows[r-1].at(-1)]});
