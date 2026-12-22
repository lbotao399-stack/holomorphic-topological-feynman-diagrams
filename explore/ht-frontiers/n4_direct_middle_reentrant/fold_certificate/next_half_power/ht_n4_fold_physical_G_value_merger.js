const fs=require("node:fs");
const zpad=2**-1070, eps=2**-52, dm=x=>x-(Math.abs(x)*eps+zpad),du=x=>x+(Math.abs(x)*eps+zpad);
const FD=(a,b=1)=>{let x=a/b;return [dm(x),du(x)];}, oo=[1,1], dd2=[2,2], hh=[.5,.5];
const da=(a,b)=>[dm(a[0]+b[0]),du(a[1]+b[1])],dn=a=>[-a[1],-a[0]],ds=(a,b)=>da(a,dn(b));
function dmu(a,b){let x=a[0]*b[0],y=a[0]*b[1],z=a[1]*b[0],w=a[1]*b[1];return [dm(Math.min(x,y,z,w)),du(Math.max(x,y,z,w))];}
function ddi(a,b){if(b[0]<=0&&b[1]>=0)throw "double division";let x=a[0]/b[0],y=a[0]/b[1],z=a[1]/b[0],w=a[1]/b[1];return [dm(Math.min(x,y,z,w)),du(Math.max(x,y,z,w))];}
function dqp(a,n){let z=oo;while(n--)z=dmu(z,a);return z;}


const exp=[];for(let d=0;d<=3;d++)for(let i=d;i>=0;i--)exp.push([i,d-i]);
let Z=process.argv.slice(2).map(p=>JSON.parse(fs.readFileSync(p,"utf8").trim())).sort((a,b)=>a.who-b.who);
if(Z.length!==3||Z.some((p,i)=>p.who!==i||JSON.stringify(p.IND)!==JSON.stringify(exp)||p.jet.length!==exp.length||p.panels.length!==7||p.jet.some(x=>x.length!==2||x.some(y=>!Number.isFinite(y))||x[0]>x[1])))throw Error("wrong raw G-sector receipt");
const P=exp.map((_,k)=>da(da(Z[0].jet[k],Z[1].jet[k]),Z[2].jet[k]));
const ac=FD(842,10000000000)[1],aq=FD(637,100000000)[1],um=4359349899973,
 rc=FD(1,512),rq=FD(1,40),x=ddi([ac,ac],rc),y=ddi([aq,aq],rq);
if(x[1]>=y[0]||y[1]>=.5)throw Error("wrong radii");
function mon(b,n){if(!n)return oo;let m=dqp([b,b],n)[1];return [n%2?-m:0,m];}
let V=P.reduce((v,w,k)=>{let [i,j]=exp[k];return da(v,dmu(w,dmu(mon(ac,i),mon(aq,j))));},[0,0]);
let t=ddi(dmu([um,um],dqp(y,4)),dmu(ds(oo,ddi(x,y)),ds(oo,y)))[1];
let G=da(V,[-t,t]),sign=G[0]>0?1:G[1]<0?-1:0;
console.log(JSON.stringify({sign,G,remainder:t,polynomial:V,coeffs:P,counts:Z.map(x=>x.panels)},null,2));if(!sign)process.exitCode=1;
