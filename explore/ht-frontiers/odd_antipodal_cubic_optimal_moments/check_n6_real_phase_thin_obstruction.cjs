const text=console.log;
const gcd=(a,b)=>b?gcd(b,a%b):a<0n?-a:a, R=(n,d=1)=>{n=BigInt(n);d=BigInt(d);let g=gcd(n,d)*(d<0n?-1n:1n);return [n/g,d/g]}, add=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),neg=a=>[-a[0],a[1]],sub=(a,b)=>add(a,neg(b)),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]), eq=(a,b)=>a[0]===b[0]&&a[1]===b[1],fact=n=>Array.from({length:n},(_,i)=>BigInt(i+1)).reduce((x,y)=>x*y,1n);
const rise=(x,n)=>Array.from({length:n},(_,i)=>add(x,R(i))).reduce(mul,R(1));
const bin=(n,j)=>j<0||j>n?0n:fact(n)/(fact(j)*fact(n-j)); const om=(n,i)=>R((-1n)**BigInt(i<0?0:i)*bin(n,i));

const C=(x,y=1)=>new Map([[0,R(x,y)]]), pa=(a,b)=>{let z=new Map(a);for(let [i,v] of b){let c=add(z.get(i)??R(0),v);if(c[0])z.set(i,c);else z.delete(i);}return z;},ps=(a,k)=>new Map([...a].map(([i,v])=>[i,mul(v,k)])),pm=(a,b)=>{let z=new Map;for(let [i,u] of a)for(let [j,v]of b)z=pa(z,new Map([[i+j,mul(u,v)]]));return z;}, pw=(a,n)=>{let c=C(1);while(n--)c=pm(c,a);return c;};
let p1=new Map([[100,R(1)]]), p2=new Map([[1,R(1)]]), p3=pa(ps(pm(p1,p2),R(3,2)),ps(pw(p1,3),R(-5,8)));
let c1=pa(p1,C(3)),c2=pa(pa(p2,ps(p1,R(3))),C(6)),c3=pa(pa(pa(p3,ps(p2,R(3))),ps(p1,R(6))),C(10));
let p4=pa(pa(ps(c3,R(-3)),ps(c2,R(3))),ps(c1,R(-1))),p5=pa(ps(c3,R(3)),ps(c2,R(-1))),p6=ps(c3,R(-1));
let P=[C(1),p1,p2,p3,p4,p5,p6],h=[C(1)];
for(let n=1;n<=7;n++){let z=C(0);for(let j=1;j<=Math.min(n,6);j++) z=pa(z,ps(pm(P[j],h[n-j]),R(j-2*n,2*n)));h.push(z);}

let coeff=(e,j)=>{let z=new Map;for(let [i,v] of e)if(i%100===j) z.set(Math.floor(i/100),v);return z};
let A=[2,1,0].map(i=>coeff(h[5],i)),B=[3,2,1,0].map(i=>coeff(h[7],i));
let rows=[...Array(3)].map((_,j)=>[...Array(5)].map((_,i)=>A[i-j]||C(0))).concat([...Array(2)].map((_,j)=>[...Array(5)].map((_,i)=>B[i-j]||C(0))));
function det(M){if(M.length===1)return M[0][0];let n=M.length;return M[0].reduce((z,e,i)=>pa(z,ps(pm(e,det(M.slice(1).map(row=>row.filter((_,j)=>j!==i)))),R((i%2)?-1:1))),C(0));}
let res=det(rows);
let pp=Array.from({length:16},(_,i)=>res.get(i+2)??R(0));
const trim=a=>{while(a.length&&!a[a.length-1][0])a.pop();return a;}, deriv=a=>a.slice(1).map((v,i)=>mul(v,R(i+1)));
function rem(a,b){a=a.slice();while(a.length>=b.length){let r=div(a[a.length-1],b[b.length-1]), j=a.length-b.length;for(let i=0;i<b.length;i++)a[j+i]=sub(a[j+i],mul(r,b[i]));trim(a);}return a;}
function prim(a){let d=a.reduce((p,q)=>p*q[1]/gcd(p,q[1]),1n);let z=a.map(x=>x[0]*(d/x[1])),g=z.reduce(gcd,0n);return z.map(v=>R(v/g));}
let seq=[pp,deriv(pp)];while(seq[seq.length-1].length>1){let b=rem(seq[seq.length-2],seq[seq.length-1]).map(neg);if(!b.length)break;seq.push(prim(b));}
const value=(a,x)=>a.reduceRight((p,c)=>add(mul(p,x),c),R(0));
const varC=(a)=>a.filter(Boolean).reduce((z,k,i,v)=>z+(i&&k!==v[i-1]?1:0),0);
const v=x=>varC(seq.map(a=>{let z=value(a,x)[0];return z>0n?1:z<0n?-1:0;}));
const ni=varC(seq.map(a=>Number((a[a.length-1][0]>0n?1n:-1n)*(-1n)**BigInt(a.length-1))));
text({degrees:seq.map(x=>x.length-1),infinity:ni,zero:v(R(0)),left:v(R(-100))});

let cert=[[-2396889,1000000,-2396886,1000000],[-1103000,1000000,-1102996,1000000],[-2313354,10000000,-2313345,10000000]];
let counts=cert.map(([a,b,c,d])=>v(R(a,b))-v(R(c,d)));text(counts);
if(ni-v(R(0))!==3||counts.some(c=>c!==1))throw 'Sturm';
