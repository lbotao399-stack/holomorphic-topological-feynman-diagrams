const text=console.log;
const data=(()=>{
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a, R=(n,d=1)=>{n=BigInt(n);d=BigInt(d);let g=gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g]}, add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((x,y)=>x*y,1n);
const rise=(x,n)=>Array.from({length:n},(_,i)=>add(x,R(i))).reduce(mul,R(1));
const bin=(n,j)=>j<0||j>n?0n:fact(n)/(fact(j)*fact(n-j)); const om=(n,i)=>R((-1n)**BigInt(i<0?0:i)*bin(n,i));

const C=(x,y=1)=>new Map([[0,R(x,y)]]), pa=(a,b)=>{let z=new Map(a);for(let [i,v] of b){let c=add(z.get(i)??R(0),v);if(c[0])z.set(i,c);else z.delete(i);}return z;},ps=(a,k)=>new Map([...a].map(([i,v])=>[i,mul(v,k)])),pm=(a,b)=>{let z=new Map;for(let [i,u] of a)for(let [j,v]of b)z=pa(z,new Map([[i+j,mul(u,v)]]));return z;}, pw=(a,n)=>{let c=C(1);while(n--)c=pm(c,a);return c;};
let p1=new Map([[100,R(1)]]), p2=new Map([[1,R(1)]]), p3=pa(ps(pm(p1,p2),R(3,2)),ps(pw(p1,3),R(-5,8)));
let c1=pa(p1,C(3)),c2=pa(pa(p2,ps(p1,R(3))),C(6)),c3=pa(pa(pa(p3,ps(p2,R(3))),ps(p1,R(6))),C(10));
let p4=pa(pa(ps(c3,R(-3)),ps(c2,R(3))),ps(c1,R(-1))),p5=pa(ps(c3,R(3)),ps(c2,R(-1))),p6=ps(c3,R(-1));
let P=[C(1),p1,p2,p3,p4,p5,p6],h=[C(1)];
for(let n=1;n<=9;n++){let z=C(0);for(let j=1;j<=Math.min(n,6);j++) z=pa(z,ps(pm(P[j],h[n-j]),R(j-2*n,2*n)));h.push(z);}

let coeff=(e,j)=>{let z=new Map;for(let [i,v] of e)if(i%100===j) z.set(Math.floor(i/100),v);return z};
let A=[2,1,0].map(i=>coeff(h[5],i)),B=[3,2,1,0].map(i=>coeff(h[7],i));
let rows=[...Array(3)].map((_,j)=>[...Array(5)].map((_,i)=>A[i-j]||C(0))).concat([...Array(2)].map((_,j)=>[...Array(5)].map((_,i)=>B[i-j]||C(0))));
function det(M){if(M.length===1)return M[0][0];let n=M.length;return M[0].reduce((z,e,i)=>pa(z,ps(pm(e,det(M.slice(1).map(row=>row.filter((_,j)=>j!==i)))),R((i%2)?-1:1))),C(0));}
let res=det(rows);
const serial=M=>[...M].map(([i,v])=>[i,v.map(String)]);
return {h5:serial(h[5]),h7:serial(h[7]),h9:serial(h[9]),res:serial(res)};

})();
const Q=1n<<96n, abs=x=>x<0n?-x:x, fl=(a,b)=>b<0n?fl(-a,-b):a<0n?-((-a+b-1n)/b):a/b, min=a=>a.reduce((x,y)=>x<y?x:y),max=a=>a.reduce((x,y)=>x>y?x:y);
const F=(a,b=1)=>[fl(BigInt(a)*Q,BigInt(b)),-fl(-BigInt(a)*Q,BigInt(b))], add=(a,b)=>[a[0]+b[0],a[1]+b[1]], neg=a=>[-a[1],-a[0]], sub=(a,b)=>add(a,neg(b)), mul=(a,b)=>{let p=a.flatMap(x=>b.map(y=>x*y));return [fl(min(p),Q),-fl(-max(p),Q)]}, div=(a,b)=>{if(b[0]<=0n&&b[1]>=0n)throw "div";let p=a.flatMap(x=>b.map(y=>fl(x*Q,y))),q=a.flatMap(x=>b.map(y=>-fl(-x*Q,y)));return [min(p),max(q)]}, isq=n=>{if(n<0n)throw "sqrt";if(n===0n)return n;let x=1n<<BigInt((n.toString(2).length+1)>>1);while(true){let y=(x+n/x)>>1n;if(y>=x)return x;x=y}}, sq=a=>[isq(a[0]*Q),1n+isq(a[1]*Q)], pw=(a,n)=>{let r=F(1);while(n--)r=mul(r,a);return r}, show=a=>a.map(x=>Number(x)/Number(Q));




const ep=(p,x,y)=>p.reduce((acc,[i,v])=>add(acc,mul(F(BigInt(v[0]),BigInt(v[1])),mul(pw(x,Math.floor(i/100)),pw(y,i%100)))),F(0));
const up=(p,x,shift=0)=>p.reduce((acc,[i,v])=>i<shift?acc:add(acc,mul(F(BigInt(v[0])*(shift?BigInt(i):1n),BigInt(v[1])),pw(x,i-shift))),F(0));
const l=F(-2313354,10000000),r=F(-2313345,10000000),x=[l[0],r[1]];
const cf=j=>data.h5.filter(([i])=>i%100===j).map(([i,v])=>[Math.floor(i/100),v]);
let [C,B,A]=[0,1,2].map(j=>up(cf(j),x)), discr=sub(pw(B,2),mul(F(4),mul(A,C))),n=neg(B),d=mul(F(2),A), y=div(add(n,sq(discr)),d),other=div(sub(n,sq(discr)),d);
let c1=add(F(3),x),c2=add(add(F(6),mul(F(3),x)),y),p3=sub(mul(F(3,2),mul(x,y)),mul(F(5,8),pw(x,3))),c3=add(add(F(10),mul(F(6),x)),add(mul(F(3),y),p3));
let D=add(sub(sub(sub(mul(pw(c1,2),pw(c2,2)),mul(F(4),pw(c2,3))),mul(F(4),mul(pw(c1,3),c3))),mul(F(27),pw(c3,2))),mul(F(18),mul(c1,mul(c2,c3))));
let sep=add(add(F(1),c1),add(c2,c3));
let checks=[up(data.res,l),up(data.res,r),up(data.res,x,1),discr,ep(data.h7,x,other),D,c1,c3,ep(data.h9,x,y)];
text(checks.map(show)); if(!(checks[0][1]<0n&&checks[1][0]>0n&&checks[2][0]>0n&&checks[3][0]>0n&&checks[4][0]>0n&&checks[5][0]>0n&&checks[6][0]>0n&&checks[7][1]<0n&&checks[8][1]<0n&&sep[1]<0n))throw "fail";
