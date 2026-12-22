const text = console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));

const I=(a,b)=>[a[0],b[1]], choose=(n,j)=>{if(j<0||j>n)return 0;let r=1;for(let i=1;i<=j;i++)r=r*(n-i+1)/i;return r},fac=n=>n<=1?1:n*fac(n-1);
const A=(a,b)=>a.map((v,i)=>add(v,b[i])), M=(a,b)=>[mul(a[0],b[0]),...a.slice(1).map((v,i)=>add(mul(v,b[0]),mul(a[0],b[i+1])))], C=a=>[a,F(0),F(0),F(0)], S=a=>{let q=sq(a[0]);return [q,...a.slice(1).map(v=>div(v,mul(F(2),q)))]}, P=(a,n)=>{let r=C(F(1));while(n--)r=M(a,r);return r};
const D=(x,e,s)=>{let arr=[[[add(mul(F(4),x),e),F(4),F(1),F(0)],1],[[sub(mul(F(4),x),e),F(4),F(-1),F(0)],1],[[sub(s,x),F(-1),F(0),F(1)],3],...[-3,-2,-1,2,4].map(j=>[[sub(add(neg(x),F(j,100000)),mul(F(3,5),s)),F(-1),F(0),F(-3,5)],1])];
let tab=Array.from({length:6},()=>Array.from({length:6},()=>C(F(0))));tab[0][0]=C(F(1));let ld=[F(0),F(0),F(0)];
for(let [v,alpha] of arr){let u=S(A(C(F(1)),M(v,v)));for(let d=0;d<3;d++)ld[d]=add(ld[d],div(mul(F(alpha,2),mul(v[0],v[d+1])),mul(u[0],u[0])));
let t=Array.from({length:6},()=>Array.from({length:6},()=>C(F(0))));for(let i=0;i<=5;i++)for(let j=0;i+j<=5;j++){let r=C(F(1));for(let l=0;l<i+j;l++)r=M(r,C(F(alpha+2*l,2)));t[i][j]=M(M(r,C(F(1,fac(i)*fac(j)))),M(P(u,i),P(v,j)));}
let nt=Array.from({length:6},()=>Array.from({length:6},()=>C(F(0))));for(let i=0;i<=5;i++)for(let j=0;i+j<=5;j++)for(let l=0;l<=i;l++)for(let m=0;m<=j;m++)nt[i][j]=A(nt[i][j],M(tab[i-l][j-m],t[l][m]));tab=nt;
}
function K(n){let out=C(F(0));for(let h=1;h<=n;h++)for(let r=0;2*r<=h;r++){let i=n-h,j=h-2*r, f=F([0,1,1,1,3,3][h]*choose(n-1,h-1)*choose(h,2*r)*(-1)**h,[1,1,2,2,8,8][h]);for(let z=0;z<r;z++)f=mul(f,F(2*z+1,5+n-2*r+2*z));let den=1;for(let z=0;z<i+j;z++)den*=5+z;out=A(out,M(tab[i][j],C(mul(f,F(fac(i)*fac(j),den)))));}return out;}
return [K(3),K(5),ld];
};
let elo=F(2499,10000000),ehi=F(2501,10000000), wlo=F(-1,100000000),whi=F(1,100000000), e=I(elo,ehi),w=I(wlo,whi), xlo=F(10868839,10000000),xhi=F(10868840,10000000),x=I(xlo,xhi);
let [k3,k5,ld]=D(x,e,w),xc=F(108688395,100000000),ec=F(1,4000),wc=F(0), center=D(xc,ec,wc)[0][0], shifts=add(mul(k3[2],I(F(-1,100000000),F(1,100000000))),mul(k3[3],w)), ce=add(center,shifts), edge=t=>add(ce,mul(k3[1],sub(t,xc)));
let retune=k3.slice(2).map(t=>neg(div(t,k3[1]))), logL=retune.map((t,j)=>add(add(ld[j+1],mul(ld[0],t)),div(add(k5[j+2],mul(k5[1],t)),k5[0]))), mm=[neg(retune[0]),sub(F(1),retune[1])];
let det=sub(mul(logL[0],mm[1]),mul(logL[1],mm[0]));
text({k3:k3.map(show),k5:k5.map(show),center:show(center),edge:[show(edge(xlo)),show(edge(xhi))],logL:logL.map(show),mm:mm.map(show),det:show(det)});

const less=(i,a,b)=>i[1]<F(a,b)[0], more=(i,a,b)=>i[0]>F(a,b)[1], chk=(z,msg)=>{if(!z)throw msg;};
chk(more(edge(xlo),1,20000000)&&less(edge(xhi),-1,25000000),"endpoint");
chk(less(k3[1],-9,10)&&less(k5[0],-7,1),"sign");
let pre=[mul(F(-4000),logL[0]),mul(F(-4000),logL[1]),mm[0],mm[1]];
for(let [i,a,b,c,d] of [[0,96,100,113,100],[1,-91,1000,91,1000],[2,-1,10000,1,10000],[3,999,1000,1001,1000]])chk(more(pre[i],a,b)&&less(pre[i],c,d),"Jacobian "+i);
text({pass:true,pre:pre.map(show)});

