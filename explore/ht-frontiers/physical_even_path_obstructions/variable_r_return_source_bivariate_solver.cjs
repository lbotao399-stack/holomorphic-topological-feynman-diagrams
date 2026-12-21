
const INPUT=DATA.rows; const PARS=DATA.pars; const KRHS=PARS.length;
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
 if(!Array.isArray(w.F)||w.F.length!==KRHS||w.F.some(x=>!Number.isInteger(x)||x<0||x>=P))throw ['bad rhs',w];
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
 for(let k=c;k<NC+KRHS;k++)M[c][k]=M[c][k]*di%P;
 for(let i=0;i<M.length;i++)if(i!==c&&M[i][c]){
  const a=M[i][c];for(let k=c;k<NC+KRHS;k++)M[i][k]=norm(M[i][k]-a*M[c][k]);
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

const choose=(n,k)=>k<0||k>n?0:Array.from({length:k},(_,i)=>n-i).reduce((a,b)=>a*b,1)/Array.from({length:k},(_,i)=>i+1).reduce((a,b)=>a*b,1);
const basis=Array.from({length:8},(_,i)=>Array.from({length:8-i},(_,j)=>[i,j])).flat();
if(basis.some(([i,j],k)=>PARS[k][0]!==i+1||PARS[k][1]!==1000+j))throw 'wrong triangle grid';
const idx=new Map(basis.map(([i,j],k)=>[10*i+j,k]));
const diffs=coordinates.map(coords=>basis.map(([i,j])=>{
 let s=0;for(let u=0;u<=i;u++)for(let v=0;v<=j;v++)s=norm(s+((i-u+j-v)%2?-1:1)*choose(i,u)*choose(j,v)*coords[idx.get(10*u+v)]);
 return s;
}));
const rFact=Array.from({length:8},(_,k)=>Array.from({length:k},(_,i)=>i+1).reduce((a,x)=>a*x,1));
const invFact=rFact.map(inv);
function binField(x,k){let y=1;for(let i=0;i<k;i++)y=y*norm(x-i)%P;return y*invFact[k]%P}
function at(d,r,xi){
 return norm(basis.reduce((s,[i,j],k)=>(s+d[k]*binField(r-1,i)%P*binField(xi-1000,j))%P,0));
}
if(PARS.some(([r,xi],k)=>coordinates.some((v,i)=>v[k]!==at(diffs[i],r,xi))))throw 'triangle or held-out parameter node failed';
const BASE={
 1000003:[[279378,392299,751324,977424,442541,826381,866662,466189],[821864,503800,535878,255483,640367,269465,529433,905840]],
 1000033:[[627570,220555,731308,294098,28987,40101,997650,857011],[776360,60943,274573,779647,803038,795083,511418,756286]]
}[P];
if(BASE&&BASE.some((b,i)=>Array.from({length:8},(_,k)=>k).some(k=>evalP(b,k+1)!==at(diffs[i],k+1,1000))))throw 'old baseline compact vectors differ';
function rPolys(xi){
 // Use z=r-1 variable, no shift of degree/resultant. interp() expects x=i+1,
 // so it returns coefficients in r itself using samples at r=1..8.
 return diffs.map(d=>interp(Array.from({length:8},(_,i)=>at(d,i+1,xi))));
}
const leading=diffs.map(d=>d[idx.get(70)]*invFact[7]%P);
if(leading.some(x=>!x)||BASE&&leading.some((v,i)=>v!==BASE[i][7]))throw 'confirmed r-degree preservation failed';
function sylv(a,b){
 const n=7,N=14;
 if(a.length!==8||b.length!==8||a[7]!==leading[0]||b[7]!==leading[1])throw 'r degree support wrong';
 let X=Array.from({length:N},(_,i)=>Array.from({length:N},(_,j)=>{
  const f=i<n?a:b,k=j-(i%n);return k<0||k>n?0:f[n-k];
 }));
 let det=1;
 for(let i=0;i<N;i++){
  let j=i;while(j<N&&!X[j][i])j++;if(j===N)return 0;
  if(i!==j){[X[i],X[j]]=[X[j],X[i]];det=norm(-det)}
  const d=X[i][i],di=inv(d);det=det*d%P;
  for(let j=i+1;j<N;j++){const t=X[j][i]*di%P;for(let k=i;k<N;k++)X[j][k]=norm(X[j][k]-t*X[i][k]);}
 }
 return det;
}
function euclidRes(a,b){
 let m=a.length-1,n=b.length-1;
 if(n<0)return 0;
 if(n===0)return pow(b[0],m);
 const c=rem(a,b);if(!c.length)return 0;
 return norm(((m*n)%2?-1:1)*pow(b[n],m-(c.length-1))%P*euclidRes(b,c));
}
const vals=Array.from({length:50},(_,i)=>sylv(...rPolys(1001+i)));
const RP=interp(vals);
const extra=[997,998,999,1000,1051,1052,1122];
for(const xi of extra){
 const f=rPolys(xi),direct=sylv(...f),viaEuclid=euclidRes(...f),poly=evalP(RP,norm(xi-1000));
 if(direct!==viaEuclid||poly!==direct)throw ['resultant holdout',P,xi,direct,viaEuclid,poly];
}
if(!RP.length||!evalP(RP,0)||RP.length>50)throw 'resultant support not established at source baseline';
const xiRoots=[];
for(let i=0;i<P;i++)if(evalP(RP,i)===0)xiRoots.push(norm(i+1000));
const common=[];
for(const xi of xiRoots){
 const polys=rPolys(xi);if(sylv(...polys))throw 'false resultant root';
 const g=gcd(...polys);if(g.length<=1)throw 'lost resultant r degree';
 const rRoots=[];
 for(let r=0;r<P;r++)if(evalP(g,r)===0)rRoots.push(r);
 for(const r of rRoots)if(polys.some(p=>evalP(p,r)!==0))throw 'false common root';
 common.push({xi,g,rRoots});
}
console.log(JSON.stringify({P,rows:M.length,rank:NC,pivotZ,pivotUnit:unit,directDet,pars:PARS,basis,diffs,leading,means:'Newton binom(r-1,i)*binom(xi-1000,j)',resShift:1000,resPoly:RP,xiRoots,common,fieldPairs:common.reduce((s,q)=>s+q.rRoots.length,0)}));
