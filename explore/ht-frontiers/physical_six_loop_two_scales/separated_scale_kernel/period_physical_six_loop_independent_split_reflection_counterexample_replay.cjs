console.log((()=>{

const C=[[0,1,1,0,0,0,-1,1,0,0,0,0,0],[-1,0,0,0,-1,0,-1,0,1,0,0,0,0],[0,1,0,0,-1,0,-1,0,0,1,0,0,0],[0,0,0,0,-1,-1,-1,0,0,0,1,0,0],[-1,0,0,1,-1,-1,-1,0,0,0,0,1,0],[1,1,1,-1,0,0,0,0,0,0,0,0,1]];
const E=['01','12','23','04','56','67','15','35','06','26','17','47','34'];
const g=E.map(e=>e==='34'?1:['04','15','35','06','26','17'].includes(e)?1000:0);
function mat(A,B){return A.map(r=>B[0].map((_,j)=>r.reduce((z,x,i)=>z+x*B[i][j],0)))}
function transp(A){return A[0].map((_,i)=>A.map(r=>r[i]))}
const Ct=transp(C);

function idet(A) {
 let M=A.map(r=>r.map(BigInt)),N=A.length, sign=1n,prev=1n;
 for(let j=0;j<N-1;j++){
  let k=j;while(k<N&&!M[k][j])k++;if(k===N)return 0;if(k!==j){[M[k],M[j]]=[M[j],M[k]];sign=-sign}
  let d=M[j][j];for(let i=j+1;i<N;i++)for(let l=j+1;l<N;l++){
   let z=M[i][l]*d-M[i][j]*M[j][l];if(z%prev)throw Error('Bareiss division');M[i][l]=z/prev;
  }prev=d;
 }
 return Number(sign*M[N-1][N-1]);
}
const ALL=(1<<12)-1,Iset=[];
const bits=m=>{let L=[];for(let i=0;i<12;i++)if(m>>i&1)L.push(i);return L}
for(let I=0;I<=ALL;I++){let a=bits(I);if(a.length!==6)continue;let b=bits(ALL^I),d=idet(C.map(r=>a.map(i=>r[i])))*idet(C.map(r=>b.map(i=>r[i])));if(!d)continue;
 let sign=a.reduce((n,i)=>n+b.filter(j=>j<i).length,0)%2;Iset.push([I,b,sign?-d:d])}
const orbit=new Map;
function perm(L){let i=L.length;
 if(i===8){
  let mp=E.map(e=>[L[Number(e[0])],L[Number(e[1])]]);
  let ep=mp.map(a=>E.indexOf(a.slice().sort().join(''))), char=ep.reduce((a,j,i)=>a+ep.slice(i+1).filter(k=>k<j).length,0)%2?-1:1;
  let gg=Array(13).fill(0);
  for(let j=0;j<13;j++)gg[ep[j]]=(mp[j][0]<mp[j][1]?1:-1)*g[j];
  let la=Array(8).fill(0);E.forEach((e,j)=>{la[e[0]]+=gg[j];la[e[1]]-=gg[j]});
  let k=[la.map(x=>x).join(','),la.map(x=>-x).join(',')].sort()[0];
  if(orbit.has(k))orbit.get(k)[0]+=char;else orbit.set(k,[char,gg]);return;
 }
 for(let k=0;k<8;k++)if(!L.includes(k)&&L.every((l,j)=>E.includes([i,j].sort().join(''))===E.includes([k,l].sort().join(''))))perm([...L,k]);
}
perm([]);if(orbit.size!==8||Iset.length!==216)throw Error('physical counts');

const D=10n**40n;
const floor=(a,b)=>{if(b<=0n)throw Error('sign');let q=a/b;return a<0n&&a%b!==0n?q-1n:q};
const ceil=(a,b)=>-floor(-a,b);
const I=(a,b=1)=>[floor(BigInt(a)*D,BigInt(b)),ceil(BigInt(a)*D,BigInt(b))];
const add=([a,b],[c,d])=>[a+c,b+d],neg=([a,b])=>[-b,-a],sub=(a,b)=>add(a,neg(b));
function mul([a,b],[c,d]){let z=[a*c,a*d,b*c,b*d],lo=z.reduce((a,b)=>a<b?a:b),hi=z.reduce((a,b)=>a>b?a:b);return [floor(lo,D),ceil(hi,D)]}
function inv([a,b]){if(b<0n)return neg(inv([-b,-a]));if(a<=0n)throw Error('zero overlap');return [floor(D*D,b),ceil(D*D,a)]}
const div=(a,b)=>mul(a,inv(b)), sq=a=>mul(a,a), SUM=A=>A.reduce(add,I(0));
const CM=C.map(r=>r.map(v=>I(v))),CMT=transp(CM);
function mm(A,B){return A.map(r=>B[0].map((_,j)=>SUM(r.map((v,i)=>mul(v,B[i][j])))))}
function mi(A){let n=A.length,M=A.map((r,j)=>[...r,...r.map((_,k)=>I(+(j===k)))]);
 const score=a=>a[0]+a[1]>0n?a[0]+a[1]:-a[0]-a[1];
 for(let j=0;j<n;j++){
  let p=j;for(let i=j+1;i<n;i++)if(score(M[i][j])>score(M[p][j]))p=i;
  [M[p],M[j]]=[M[j],M[p]];
  let a=inv(M[j][j]);for(let k=j+1;k<2*n;k++)M[j][k]=mul(M[j][k],a);
  M[j][j]=I(1);
  for(let i=0;i<n;i++)if(i!==j){let v=M[i][j];for(let k=j+1;k<2*n;k++)M[i][k]=sub(M[i][k],mul(v,M[j][k]));M[i][j]=I(0)}
 }
 return M.map(r=>r.slice(n));
}
const ZZ=[I(49,100),I(49,100),I(1,50)],P=[[1,6,4],[1,6,3]],V=[[0,7],[2,5]];
const base=[[I(2,5),I(3,20),I(5,8)],[I(17,20),I(3,5),I(3,8)]];
function tm(bits1,bits2){
 let t=[];
 for(let side=0;side<2;side++){
  let mask=side?bits2:bits1;
  let theta=base[side].map((a,i)=>mask>>i&1?sub(I(1),a):a);
  for(let l=0;l<2;l++){
   let a=theta.map((a,i)=>mul(ZZ[i],l?sub(I(1),a):a));
   let den=SUM([mul(a[0],a[1]),mul(a[1],a[2]),mul(a[0],a[2])]);
   for(let i=0;i<3;i++)t[E.indexOf([P[side][i],V[side][l]].sort().join(''))]=div(a[i],den);
  }
 }return t;
}
const Rweights=[I(32,11),I(-568,385),I(256,165),I(-163,385),I(416,1925)];
const starts=['93246951420315202781230155449399','66120938646626451366139959501990','23861918608319690863050172168071'];
const rootpol=n=>231n*n**6n-315n*n**4n*D**2n+105n*n**2n*D**4n-5n*D**6n;
let qx=[];
for(let z of starts){let a=BigInt(z)*10n**(40n-BigInt(z.length)),b=a+10n**(40n-BigInt(z.length));if(rootpol(a)*rootpol(b)>=0n)throw Error('bad root');qx.push([a,b],[-b,-a])}
const dP=x=>div(SUM([mul(I(1386),mul(sq(sq(x)),x)),mul(I(-1260),mul(sq(x),x)),mul(I(210),x)]),I(16));
const Qnodes=qx.map(x=>[div(add(I(1),x),I(2)),inv(mul(sub(I(1),sq(x)),sq(dP(x))))]);
const BB=Array.from({length:4096},(_,i)=>bits(i));
function radial(s0,t0){
 let t=t0.map((x,i)=>E[i].includes('0')||E[i].includes('7')?mul(s0,x):x);
 let M=mm(CM.map(r=>r.slice(0,12).map((a,i)=>mul(a,t[i]))),CMT.slice(0,12));
 let K=mm(mm(CMT,mi(M)),CM),v=K.map(r=>r[12]), kr=div(add(s0,I(1)),I(49,50)), Kvv=v.map(a=>v.map(b=>mul(a,b)));
 let out=I(0);
 for(let e=1;e<=5;e++){
  let lam=mul(kr,I(e,6)),VV=v.map(a=>mul(a,lam)),KK=K.map((r,i)=>r.map((a,j)=>sub(a,mul(lam,Kvv[i][j]))));
  let memo=new Map([[0,I(1)]]);
  function haf(Ix){if(memo.has(Ix))return memo.get(Ix);let [i,...J]=BB[Ix],v=SUM(J.map(j=>mul(KK[i][j],haf(Ix^(1<<i)^(1<<j)))));memo.set(Ix,v);return v;}
  let atom=I(0);
  for(let [w,source0] of orbit.values()){
   let gg=source0.map(a=>I(a)),tg=t.map((a,i)=>mul(a,gg[i]));
   let y=K.map((r,j)=>sub(gg[j],SUM(tg.map((a,i)=>mul(r[i],a)))));
   let Y=y.map((a,j)=>sub(a,mul(y[12],VV[j])));
   for(let [Ix,J,k] of Iset){
    let v=mul(haf(Ix),I(w*k));for(let j of J)v=mul(v,Y[j]);atom=add(atom,v);
   }
  }
  out=add(out,mul(atom,Rweights[e-1]))
 }return out;
}
function integ(i,j){
 let t0=tm(i,j),z=I(0);
 for(let [q,omega] of Qnodes){
  let w1=sub(I(1),q),s=div(q,w1);
  z=add(z,mul(mul(omega,div(sq(q),w1)),radial(s,t0)));
 }
 if(z[0]<=700000000000000n*D || z[1]>=1300000000000000n*D)throw Error('uncertified bracket '+i+','+j+' '+ z);
 return [i,j,...z.map(x=>Number(x)/Number(D))];
}

const swap=i=>2*(i%2)+Math.floor(i/2),all=[];
for(let i=0;i<4;i++)for(let j=0;j<4;j++){let k=swap(j),l=swap(i);if(i<k||i===k&&j<=l)all.push(integ(i,j));}
if(all.length!==10)throw Error('orbit count');
return all;

})());
