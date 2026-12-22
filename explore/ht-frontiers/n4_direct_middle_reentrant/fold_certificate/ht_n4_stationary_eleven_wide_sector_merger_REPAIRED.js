const fs=require("node:fs");
const zpad=2**-1070, eps=2**-52, dm=x=>x-(Math.abs(x)*eps+zpad),du=x=>x+(Math.abs(x)*eps+zpad);
const FD=(a,b=1)=>{let x=a/b;return [dm(x),du(x)];}, oo=[1,1], dd2=[2,2], hh=[.5,.5];
const da=(a,b)=>[dm(a[0]+b[0]),du(a[1]+b[1])],dn=a=>[-a[1],-a[0]],ds=(a,b)=>da(a,dn(b));
function dmu(a,b){let x=a[0]*b[0],y=a[0]*b[1],z=a[1]*b[0],w=a[1]*b[1];return [dm(Math.min(x,y,z,w)),du(Math.max(x,y,z,w))];}
function ddi(a,b){if(b[0]<=0&&b[1]>=0)throw "double division";let x=a[0]/b[0],y=a[0]/b[1],z=a[1]/b[0],w=a[1]/b[1];return [dm(Math.min(x,y,z,w)),du(Math.max(x,y,z,w))];}
function dqp(a,n){let z=oo;while(n--)z=dmu(z,a);return z;}

const ZERO=[0,0];

function Kcheck(C,B,RqInv=96){
let [indices,coef]=C,M=B[0][1];
let ac=FD(11,100000000)[1],aq=FD(11,1000000)[1],dc=[-ac,ac],dq=[-aq,aq],X=[dc,dq];
let a=(i,j)=>coef[indices.findIndex(x=>x[0]===i&&x[1]===j)],N=6;
function jet(p,q){
 let m=p+q,z=ZERO;
 for(let [i,j] of indices)if(i>=p&&j>=q){
 let k=1;for(let n=i;n>i-p;n--)k*=n;for(let n=j;n>j-q;n--)k*=n;
 z=da(z,dmu(dmu(FD(k),a(i,j)),dmu(dqp(dc,i-p),dqp(dq,j-q))));}
 let Rc=FD(1,512),Rq=FD(1,RqInv),xx=ddi([ac,ac],Rc),yy=ddi([aq,aq],Rq),
     t=ddi(dmu(dmu([M,M],FD(m===1?N:N*(N-1))),dqp(yy,N-m)),dmu(dmu(dmu(dqp(Rc,p),dqp(Rq,q)),ds(oo,ddi(xx,yy))),ds(oo,dmu(FD(2),yy))))[1];
 return [da(z,[-t,t]),t];}
let z=[jet(1,0),jet(0,1),jet(1,1),jet(0,2)], 
J=[[z[0][0],z[1][0]],[z[2][0],z[3][0]]],G=[a(0,0),a(0,1)],mid=x=>(x[0]+x[1])/2;
let d=mid(a(1,0))*mid(dmu(FD(2),a(0,2)))-mid(a(0,1))*mid(a(1,1));
let Y=[[mid(dmu(FD(2),a(0,2)))/d,-mid(a(0,1))/d],[-mid(a(1,1))/d,mid(a(1,0))/d]].map(A=>A.map(x=>[x,x]));
let dot=(A,B)=>A.map((x,i)=>dmu(x,B[i])).reduce(da,ZERO);
let EY=Y.map((A,i)=>Y.map((_,j)=>ds(FD(+(i===j)),dot(A,J.map(x=>x[j])))));
let K=EY.map((A,i)=>da(dn(dot(Y[i],G)),dot(A,X))),
L=EY.map((A,i)=>ddi(dot(A.map(e=>[0,Math.max(Math.abs(e[0]),Math.abs(e[1]))]),X.map(x=>[x[1],x[1]])),[X[i][1],X[i][1]])[1]);
let pass=K.every((v,i)=>v[0]>X[i][0]&&v[1]<X[i][1])&&Math.max(...L)<1&&J[0][0][0]>0&&J[1][1][0]>0;
return {pass,K,J,G,L,EY,Y,tails:z.map(w=>w[1])};}


const exp=[[34,200,382,244,376,244,376],[2,150,64,28,27,36,28],[24,161,169,164,160,162,160]],
      ind=[];for(let d=0;d<=5;d++)for(let i=d;i>=0;i--)ind.push([i,d-i]);
let sectors=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8").trim())).sort((a,b)=>a.who-b.who);
if(sectors.length!==3||sectors.some((x,i)=>x.who!==i||JSON.stringify(x.IND)!==JSON.stringify(ind)||JSON.stringify(x.panels)!==JSON.stringify(exp[i])||x.jet.length!==21||x.jet.some(y=>y.length!==2||y.some(z=>!Number.isFinite(z))||y[0]>y[1])))throw Error("wrong sector receipt");
const jet=ind.map((_,k)=>da(da(da(sectors[0].jet[k],sectors[1].jet[k]),sectors[2].jet[k]),[-du(5.19e-18*512**(ind[k][0]+ind[k][1])),du(5.19e-18*512**(ind[k][0]+ind[k][1]))])),result=Kcheck([ind,jet],[[72360230.01215154,72360231]],40);
console.log(JSON.stringify({jet,result},null,2));if(!result.pass)process.exitCode=1;
