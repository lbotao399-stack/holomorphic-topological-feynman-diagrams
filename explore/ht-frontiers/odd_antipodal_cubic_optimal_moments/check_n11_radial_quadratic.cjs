const text=console.log;
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));
const pAdd=(a,b)=>Array.from({length:Math.max(a.length,b.length)},(_,i)=>add(a[i]??F(0),b[i]??F(0))), pMul=(a,b)=>a.reduce((p,x,i)=>pAdd(p,[...Array(i).fill(F(0)),...b.map(y=>mul(x,y))]),[]), pPow=(a,n)=>{let p=[F(1)];while(n--)p=pMul(p,a);return p}, pSc=(p,t)=>p.map(c=>mul(c,t)), E=p=>p.reduce((a,c,j)=>add(a,mul(c,F(24,(j+1)*(j+2)*(j+3)*(j+4)))),F(0)), choose=(n,j)=>{if(j<0||j>n)return 0;let r=1;for(let i=1;i<=j;i++)r=r*(n-i+1)/i;return r};
function calc(x,n){let a=sq(add(F(1),mul(F(16),pw(x,2)))), b=sq(add(F(1),pw(x,2))), U=[b,sub(a,b)], V=[neg(x),mul(F(5),x)], ux0=div(x,b), ux1=sub(div(mul(F(16),x),a),ux0), UX=[ux0,ux1], VX=[F(-1),F(5)], ux=div(mul(F(4),x),a), res=[F(0),F(0),F(0)];
function term(i,j,k,l){if(i<0||j<0)return [];return pMul(pMul(pPow(U,i),pPow(V,j)),Array(k).fill(F(0)).concat([l]));}
for(let h=1;h<=n;h++)for(let r=0;2*r<=h;r++){
let i=n-h,j=h-2*r, fac=F([0,1,1,1,3,3][h]*choose(n-1,h-1)*choose(h,2*r)*(-1)**h,[1,1,2,2,8,8][h]);
for(let z=0;z<r;z++)fac=mul(fac,F(2*z+1,5+n-2*r+2*z));
let val=E(term(i,j,0,F(1))), dx=E(pAdd(pMul(term(i-1,j,0,F(i)),UX),pMul(term(i,j-1,0,F(j)),VX)));
let de=E([term(i-1,j,1,div(F(i),mul(F(2),pw(a,3)))),term(i-2,j,2,mul(F(i*(i-1),6),pw(ux,2))),term(i-1,j-1,2,mul(F(i*j,3),ux)),term(i,j-2,2,F(j*(j-1),6))].reduce(pAdd,[]));
for(let s=0;s<3;s++)res[s]=add(res[s],mul(fac,[val,dx,de][s]));
}
return res;
}
let lo=Q,hi=6n*Q/5n;
if(!(calc([lo,lo],3)[0][0]>0n&&calc([hi,hi],3)[0][1]<0n))throw 'end sign';
for(let i=0;i<24;i++){let m=(lo+hi)/2n,k=calc([m,m],3)[0];if(k[0]>0n)lo=m;else if(k[1]<0n)hi=m;else throw "straddle";}
let x=[lo,hi], k3=calc(x,3),k5=calc(x,5), x2=neg(div(k3[2],k3[1])), dlogx=add(div(mul(F(16),x),add(F(1),mul(F(16),pw(x,2)))),div(mul(F(4),x),add(F(1),pw(x,2)))), dloge=div(sub(F(1),mul(F(16),pw(x,2))),mul(F(2),pw(add(F(1),mul(F(16),pw(x,2))),2))), answer=add(add(dloge,mul(dlogx,x2)),div(add(k5[2],mul(k5[1],x2)),k5[0]));
text({x:show(x),k3:k3.map(show),k5:k5.map(show),x2:show(x2),dlogx:show(dlogx),dloge:show(dloge),answer:show(answer),exact:answer.map(String),pass:answer[0]>F(-364,1000)[1]&&answer[1]<F(-363,1000)[0]});


if (!(answer[0]>F(-364,1000)[1]&&answer[1]<F(-363,1000)[0])) throw Error('quadratic enclosure');
