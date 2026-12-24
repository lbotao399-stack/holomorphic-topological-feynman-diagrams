const DATA=JSON.parse(require('fs').readFileSync(process.argv[2] || 'variable_r_actual_rows_p1000033.json','utf8'));

const INPUT=DATA.rows;
const P=DATA.p;
const DO_BASE_ANCHOR=DATA.anchor!==false;
const norm=x=>((x%P)+P)%P;
const big=x=>Number((BigInt(x)%BigInt(P)+BigInt(P))%BigInt(P));
for(let d=2;d*d<=P;d++)if(P%d===0)throw 'non-prime';
function pow(a,n){if(n<0)return pow(pow(a,P-2),-n);let v=1;a=norm(a);while(n){if(n%2)v=v*a%P;a=a*a%P;n=Math.floor(n/2)}return v}
function inv(a){if(!a)throw 'zero inverse';return pow(a,P-2)}
const half=inv(2);
const [E0b,E1b]=["-12083172146049004000","-4032083088037004000000"];
const [U0b,U1b,U2b]=["-20129310376289099889855946995000000000","-36310038766724105487104995998000000000000","-16172755750347909975305049003000000000000000"];
const udb=["1337671338669667","1340345007669667000"], uxb=["1003201598399","804407604400600"];
const bd=udb.map(BigInt),bx=uxb.map(BigInt);
if([bd[0]*bx[0],bd[0]*bx[1]+bd[1]*bx[0],bd[1]*bx[1]].some((v,j)=>v*(-15000000000n)!==BigInt([U0b,U1b,U2b][j])))throw 'exact U factor identity';
const [e0,e1]=[E0b,E1b].map(big),[u0,u1,u2]=[U0b,U1b,U2b].map(big),[d0,d1]=udb.map(big);
if(!e1||!u2||!d1||!norm(u1*u1-4*u0*u2))throw 'bad cubic reduction';
const er=norm(-e0*inv(e1));
if(!norm(u0+u1*er+u2*er%P*er))throw 'nonseparable cubic';
function qr(r){let a=1;for(let i=0;i<=6;i++)a=a*norm(r+3*half+i)%P;return a}
if(Array.from({length:8},(_,k)=>qr(k+1)).some(x=>x===0))throw 'bad sample normalizer';
const seen=new Set(), M=[],zs=[];
for(const w of INPUT.sort((a,b)=>a.z-b.z)){
 if(w.P!==P)throw 'prime mismatch';
 if(w.skip)continue;
 const z=norm(w.z);if(seen.has(z))throw ['duplicate field node',w.z];seen.add(z);
 const le=norm(e0+e1*z),U=norm(u0+u1*z+u2*z%P*z),du=norm(u1+2*u2*z),q=le*U%P,qp=norm(e1*U+le*du);
 if(w.le!==le||w.UL!==U)throw ['exact curve mismatch',w.z,w.le,w.UL,le,U];
 const ud=norm(d0+d1*z);
 if(!q||!ud)continue;
 if(!Array.isArray(w.F)||w.F.length!==8||w.F.some(x=>!Number.isInteger(x)||x<0||x>=P))throw ['bad rhs',w];
 const D=pow(le,22)*pow(U,22)%P*pow(ud,-5)%P;
 const logD=norm(22*e1%P*inv(le)+22*du%P*inv(U)-5*d1%P*inv(ud));
 const BA=norm(qp*half-q*logD), Di=inv(D);
 const H=Array.from({length:61},(_,i)=>{const Zi=pow(z,i);return Di*norm(BA*Zi+(i?q*i%P*pow(z,i-1):0))%P});
 M.push(H.concat([1,z],w.F));zs.push(w.z);
}
if(M.length<64)throw ['need at least 64 exact geometric rows',M.length];
const originals=new Map(zs.map((z,i)=>[z,M[i].slice(0,63)]));
const keep=zs.slice(), pivotZ=[],NC=63;
let unit=1;
for(let c=0;c<NC;c++){
 let j=c;while(j<M.length&&!M[j][c])j++;
 if(j===M.length)throw ['rank failure',c];
 if(j!==c){[M[c],M[j]]=[M[j],M[c]];[keep[c],keep[j]]=[keep[j],keep[c]]}
 pivotZ.push(keep[c]);
 const d=M[c][c],di=inv(d);
 unit=unit*d%P;
 for(let k=c;k<NC+8;k++)M[c][k]=M[c][k]*di%P;
 for(let i=0;i<M.length;i++)if(i!==c&&M[i][c]){
  const a=M[i][c];for(let k=c;k<NC+8;k++)M[i][k]=norm(M[i][k]-a*M[c][k]);
 }
}
if(!unit||M.slice(NC).some(row=>row.some(x=>x!==0)))throw ['unfit heldout or zero unit'];
// For reproducibility verify determinant of the exact original 63 pivot rows in that order.
if(new Set(pivotZ).size!==NC)throw 'bad minor node list';
const minor=pivotZ.map(z=>originals.get(z).slice());let directDet=1;
for(let c=0;c<NC;c++){
 let j=c;while(j<NC&&!minor[j][c])j++;
 if(j===NC)throw 'independent minor rank failure';
 if(j!==c){[minor[j],minor[c]]=[minor[c],minor[j]];directDet=norm(-directDet)}
 const d=minor[c][c],di=inv(d);directDet=directDet*d%P;
 for(let i=c+1;i<NC;i++){const r=minor[i][c]*di%P;for(let k=c;k<NC;k++)minor[i][k]=norm(minor[i][k]-r*minor[c][k]);}
}
if(directDet!==unit)throw ['independent minor determinant mismatch',directDet,unit];
const coordinates=[M[61].slice(NC),M[62].slice(NC)];
if((P===1000003||P===1000033)&&DO_BASE_ANCHOR){
 const original=P===1000003?[714319,395639]:[665996,443894];if(coordinates.some((c,i)=>c[0]!==norm(-qr(1)*original[i])))throw ['r1 compact class differs',coordinates.map(c=>c[0])];
}
function evalP(a,x){let y=0;for(let i=a.length-1;i>=0;i--)y=(y*x+a[i])%P;return y}
function interp(values){
 let t=[],B=[1];
 for(let i=0;i<values.length;i++){
  const x=i+1,v=values[i],c=norm(v-evalP(t,x))*inv(evalP(B,x))%P;
  t.push(0);for(let j=0;j<B.length;j++)t[j]=(t[j]+c*B[j])%P;
  B.push(0);for(let j=B.length-1;j>=0;j--)B[j]=norm((j?B[j-1]:0)-x*B[j]);
 }return trim(t);
}
function trim(p){while(p.length&&p.at(-1)===0)p.pop();return p}
function rem(a,b){
 if(!b.length)throw 'zero polynomial divisor';
 a=a.slice();let ld=inv(b.at(-1));
 while(a.length>=b.length){
  const i=a.length-b.length,v=a.at(-1)*ld%P;
  for(let j=0;j<b.length;j++)a[i+j]=norm(a[i+j]-v*b[j]);trim(a);
 }return a;
}
function gcd(a,b){
 while(b.length)[a,b]=[b,rem(a,b)];
 if(!a.length)return a;const d=inv(a.at(-1));return a.map(x=>x*d%P);
}
function mul(a,b){
 if(!a.length||!b.length)return [];
 const r=Array(a.length+b.length-1).fill(0);
 for(let j=0;j<a.length;j++)for(let k=0;k<b.length;k++)r[j+k]=(r[j+k]+a[j]*b[k])%P;
 return trim(r);
}
function powpoly(a,n,G){
 let r=[1];a=rem(a,G);
 while(n){if(n%2)r=rem(mul(r,a),G);a=rem(mul(a,a),G);n=Math.floor(n/2)}
 return r;
}
const polys=coordinates.map(interp);
const G=gcd(...polys);
if(!G.length)throw 'both polynomials vanish';
let fieldG=[1];
if(G.length>1){
 const xp=powpoly([0,1],P,G);
 while(xp.length<2)xp.push(0);
 xp[1]=norm(xp[1]-1);trim(xp);
 fieldG=gcd(G,xp);
}
const special=[0,...Array.from({length:7},(_,j)=>norm(-3*half-j))].map(r=>({r,Q:qr(r),c:polys.map(p=>evalP(p,r))}));
const rootless=fieldG.length===1;
if(rootless&&special.some(x=>x.c.every(v=>v===0)))throw 'false rootless certificate';
console.log(JSON.stringify({P,rows:M.length,rank:NC,pivotZ,pivotUnit:unit,directDet,coordinates,polys,G,fieldG,rootless,special}));
