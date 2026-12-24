console.log(((p,xb)=>{

const C=[[0,1,1,0,0,0,-1,1,0,0,0,0,0],[-1,0,0,0,-1,0,-1,0,1,0,0,0,0],[0,1,0,0,-1,0,-1,0,0,1,0,0,0],[0,0,0,0,-1,-1,-1,0,0,0,1,0,0],[-1,0,0,1,-1,-1,-1,0,0,0,0,1,0],[1,1,1,-1,0,0,0,0,0,0,0,0,1]];
const E=['01','12','23','04','56','67','15','35','06','26','17','47','34'];
const g=E.map(e=>e==='34'?1:['04','15','35','06','26','17'].includes(e)?1000:0);
const mod=x=>{const a=x%p;return a<0?a+p:a};
const add=(a,b)=>mod(a+b);
const mul=(a,b)=>mod(a*b);
function pow(a,n){let o=1;a=mod(a);while(n){if(n&1)o=mul(o,a);a=mul(a,a);n>>=1}return o}
const invs=[0,1];for(let k=2;k<p;k++)invs[k]=mod(-Math.floor(p/k)*invs[p%k]);
const inv=a=>{a=mod(a);if(!a)throw Error('inverse zero');return invs[a]};
function mat(A,B){return A.map(r=>B[0].map((_,j)=>mod(r.reduce((z,x,i)=>z+x*B[i][j],0))))}
function transp(A){return A[0].map((_,i)=>A.map(r=>r[i]))}
const Ct=transp(C);
function detinv(A,want=false){let M=A.map((r,i)=>want?[...r.map(mod),...r.map((x,j)=>+(i===j))]:r.map(mod));let N=A.length,d=1;
 for(let j=0;j<N;j++){let q=j;while(q<N&&!M[q][j])q++;if(q===N)return want?[0,null]:0;if(q!==j){[M[j],M[q]]=[M[q],M[j]];d=-d}let a=M[j][j],u=inv(a);d=mul(d,a);
 if(want)for(let k=j;k<2*N;k++)M[j][k]=mul(M[j][k],u);
 for(let i=want?0:j+1;i<N;i++){if(i===j||!M[i][j])continue;let v=want?M[i][j]:mul(M[i][j],u);for(let k=j;k<(want?2*N:N);k++)M[i][k]=mod(M[i][k]-v*M[j][k]);}}
 return want?[mod(d),M.map(r=>r.slice(N))]:mod(d)}
const ALL=(1<<12)-1,Iset=[];
const bits=m=>{let L=[];for(let i=0;i<12;i++)if(m>>i&1)L.push(i);return L}
for(let I=0;I<=ALL;I++){let a=bits(I);if(a.length!==6)continue;let b=bits(ALL^I),d=detinv(C.map(r=>a.map(i=>r[i])))*detinv(C.map(r=>b.map(i=>r[i])));if(!mod(d))continue;
 let sign=a.reduce((n,i)=>n+b.filter(j=>j<i).length,0)%2;Iset.push([I,b,mod(sign?-d:d)])}
const beta=[0];for(let j=1;j<=5;j++)beta[j]=mul(j===1?2:mul(beta[j-1],2*(j-1)),inv(2*j+1));
function times(s,x,xb,ya){
 let t=[];const A=[x,ya,3],B=[xb,2,5],z=[0,5,7],dc=a=>mod(a[0]*a[1]+a[1]*a[2]+a[0]*a[2]);
 for(let u=0;u<2;u++){let P=u?[1,6,3]:[1,6,4],V=u?[2,5]:[0,7],a=u?B:A;
 for(let j=0;j<2;j++){let aa=j?z.map((k,i)=>mod(k-a[i])):a,den=inv(dc(aa));for(let i=0;i<3;i++){let e=[P[i],V[j]].sort().join('');t[E.indexOf(e)]=mod((u?1:s)*aa[i]*den);}}}
 return t
}
function pm(A,B){let out=Array(A.length+B.length-1).fill(0);
 for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)out[i+j]=add(out[i+j],mul(A[i],B[j]));return out}

function radial(s,x,xb,ya){
 let t=times(s,x,xb,ya),M=mat(C.map(r=>r.slice(0,12).map((a,i)=>mul(a,t[i]))),Ct.slice(0,12));
 let [U,Mi]=detinv(M,true);if(!U)throw Error('bad U0');
 let K=mat(mat(Ct,Mi),C),v=K.map(r=>r[12]),y=K.map((r,j)=>mod(g[j]-t.reduce((z,a,i)=>z+r[i]*a*g[i],0)));
 if(v[12]!==mul(5,inv(s+1)))throw Error('bad kappa');
 let h=0;
 for(let ell=1;ell<=5;ell++){
  let YY=y.map((r,i)=>mod(r-ell*y[12]*v[i])),KK=K.map((r,i)=>r.map((z,j)=>mod(z-ell*v[i]*v[j])));
  const memo=new Int16Array(4096);memo[0]=1;
  function haf(I){if(memo[I])return memo[I]-1; if(I===0)return 1;
   let [a,...J]=bitsC[I];let z=0;
   for(let b of J)z+=KK[a][b]*haf(I^(1<<a)^(1<<b));
   z=mod(z);memo[I]=z+1;return z;
  }
  memo[0]=2;
  let z=0;for(let [I,J,k] of Iset){let d=haf(I)*k%p;for(let j of J)d=d*YY[j]%p;z+=d;}
  h+=mod(z)*LambdaWeights[s][ell-1];
 }
 return mod(h);
}
function interpolate(X,Y){
 let n=X.length,c=Y.slice();
 for(let i=1;i<n;i++)for(let j=n-1;j>=i;j--)c[j]=mul(c[j]-c[j-1],inv(X[j]-X[j-i]));
 let a=[c[n-1]];
 for(let j=n-2;j>=0;j--){a=pm(a,[mod(-X[j]),1]);a[0]=add(a[0],c[j]);}
 return a;
}

const bitsC=Array.from({length:4096},(_,k)=>bits(k));
const fact=[1];for(let j=1;j<29;j++)fact[j]=mul(fact[j-1],j);
const Sf=Array.from({length:11},(_,i)=>i+1);
const SfWeights=Sf.map((s,j)=>{let cs=interpolate(Sf,Sf.map((_,k)=>+(k===j)));return cs.reduce((r,c,k)=>add(r,mul(c,mul(mul(fact[k],fact[10-k]),inv(fact[11])))),0)});
const Lnodes=[1,2,3,4,5];
const Lpoly=Lnodes.map((ell,j)=>interpolate(Lnodes,Lnodes.map((_,k)=>+(k===j))).map(c=>mul(c,inv(ell))));
const LambdaWeights=[];
for(let s of Sf){let kappaInv=mul(s+1,inv(5)),pref=mul(SfWeights[s-1],mul(pow(s,2),pow(s+1,9)));
 LambdaWeights[s]=Lpoly.map(cs=>mul(pref,cs.reduce((z,c,j)=>add(z,mul(mul(c,beta[j+1]),pow(kappaInv,j+1))),0)));}
function integrateS(x,xb,ya){return Sf.reduce((z,s)=>add(z,radial(s,x,xb,ya)),0)}

const ws=Array.from({length:57},(_,i)=>i+1), out=[];
for(let z of ws){
 let X=[],Y=[],ya=inv(z);
 for(let w=1;X.length<57;w++){
  let A=mod(1+3*w+3*z),B=mod(1-4*w-9*z+20*w*z),AB=mul(A,B);
  if(!AB)continue;
  let val=integrateS(inv(w),xb,ya),Ua=mul(35,mul(pow(mul(w,z),2),inv(AB)));
  X.push(w);Y.push(mul(val,mul(pow(Ua,14),pow(AB,28))));
 }
 out.push(interpolate(X,Y).slice(0,27));
}
const coeff=Array.from({length:27},(_,k)=>interpolate(ws,out.map(row=>row[k])).slice(0,27));
const D=27, arr=()=>Array.from({length:D},()=>Array(D).fill(0));
const A=arr(),B=arr(),ab=arr();A[0][0]=1;A[1][0]=3;A[0][1]=3;B[0][0]=1;B[1][0]=-4;B[0][1]=-9;B[1][1]=20;
for(let i=0;i<2;i++)for(let j=0;j<2;j++)for(let k=0;k<2;k++)for(let l=0;l<2;l++)ab[i+k][j+l]=add(ab[i+k][j+l],A[i][j]*B[k][l]);
ab[0][0]=0;let L=[];for(let i=0;i<3;i++)for(let j=0;j<3;j++)if(ab[i][j])L.push([i,j,ab[i][j]]);
let P=arr(),S=arr(),bc=1;P[0][0]=1;S[0][0]=1;
for(let d=1;d<=52;d++){let R=arr();bc=mul(bc,mul(-31-2*(d-1),inv(2*d)));
 for(let [i,j,c] of L)for(let k=0;k+i<D;k++)for(let l=0;l+j<D;l++)R[k+i][l+j]=add(R[k+i][l+j],mul(c,P[k][l]));
 P=R;for(let k=0;k<D;k++)for(let l=0;l<D;l++)S[k][l]=add(S[k][l],mul(bc,P[k][l]));
}
let R=0;for(let k=0;k<D;k++)for(let l=0;l<D;l++)R=add(R,mul(S[k][l],coeff[26-k][26-l]));return {p,xb,residue:R};

})(1013,0));
