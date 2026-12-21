console.log(((p,mode)=>{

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
function times(s,x,xb){
 let t=[];const A=[x,2,3],B=[xb,2,5],z=[3,5,7],dc=a=>mod(a[0]*a[1]+a[1]*a[2]+a[0]*a[2]);
 for(let u=0;u<2;u++){let P=u?[1,6,3]:[1,6,4],V=u?[2,5]:[0,7],a=u?B:A;
 for(let j=0;j<2;j++){let aa=j?z.map((k,i)=>mod(k-a[i])):a,den=inv(dc(aa));for(let i=0;i<3;i++){let e=[P[i],V[j]].sort().join('');t[E.indexOf(e)]=mod((u?1:s)*aa[i]*den);}}}
 return t
}
function pm(A,B){let out=Array(A.length+B.length-1).fill(0);
 for(let i=0;i<A.length;i++)for(let j=0;j<B.length;j++)out[i+j]=add(out[i+j],mul(A[i],B[j]));return out}

function radial(s,x,xb){
 let t=times(s,x,xb),M=mat(C.map(r=>r.slice(0,12).map((a,i)=>mul(a,t[i]))),Ct.slice(0,12));
 let [U,Mi]=detinv(M,true);if(!U)throw Error('bad U0');
 let K=mat(mat(Ct,Mi),C),v=K.map(r=>r[12]),y=K.map((r,j)=>mod(g[j]-t.reduce((z,a,i)=>z+r[i]*a*g[i],0)));
 if(v[12]!==mul(8,inv(s+1)))throw Error('bad kappa');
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
for(let s of Sf){let kappaInv=mul(s+1,inv(8)),pref=mul(SfWeights[s-1],mul(pow(s,2),pow(s+1,9)));
 LambdaWeights[s]=Lpoly.map(cs=>mul(pref,cs.reduce((z,c,j)=>add(z,mul(mul(c,beta[j+1]),pow(kappaInv,j+1))),0)));}
function integrateS(x,xb){return Sf.reduce((z,s)=>add(z,radial(s,x,xb)),0)}
const Deltaz=71;
const infos=[[5,6,-7,33],[7,10,-5,21]];
function info(i){
 const [a0,a1,b0,b1]=infos[i]; const abar=w=>mod(a0+a1*w),bbar=w=>mod(b0+b1*w);
 let X=[];for(let w=1;X.length<57;w++)if(abar(w)&&bbar(w))X.push(w);
 const prod=w=>mul(abar(w),bbar(w));
 const pre=w=>mul(pow(mul(Deltaz,mul(w*w,inv(prod(w)))),14),pow(prod(w),28));
 let ab=pm([a0,a1],[mod(b0),b1]),norm=ab.map(k=>mul(k,inv(ab[0])));norm[0]=0;
 let se=[1],po=[1],bc=1;
 for(let k=1;k<=26;k++){po=pm(po,norm).slice(0,27);bc=mul(bc,mul(mod(-31-2*(k-1)),inv(2*k)));for(let j=0;j<po.length;j++)se[j]=add(se[j]??0,mul(bc,po[j]));}
 let W=X.map((w,j)=>{let cc=interpolate(X,X.map((_,k)=>+(k===j)));return mul(pm(cc,se)[26],pre(w));});
 return {X,W};
}
const A=info(0),B=info(1);
function Ares(xb){return A.X.reduce((z,w,k)=>add(z,mul(A.W[k],integrateS(inv(w),xb))),0)}
if(mode==='bench')return {p,checks:[1,2].map(Ares)};
const out=B.X.reduce((z,w,k)=>add(z,mul(B.W[k],Ares(inv(w)))),0);
return {p,out};

})(1013,'double'));
