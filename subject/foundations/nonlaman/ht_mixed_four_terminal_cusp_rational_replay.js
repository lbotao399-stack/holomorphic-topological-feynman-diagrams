// Exact rational determinant replay at s=1. Run: node cusp_rational_replay.js
const abs = n => n < 0n ? -n : n;
const gcd = (a,b) => b ? gcd(b,a%b) : abs(a);
function f(n,d=1) {
  n=BigInt(n); d=BigInt(d);
  if(d<0n){n=-n;d=-d;}
  const g=gcd(n,d); return [n/g,d/g];
}
const a=(x,y)=>f(x[0]*y[1]+x[1]*y[0],x[1]*y[1]);
const m=(x,y)=>f(x[0]*y[0],x[1]*y[1]);
const n=x=>f(-x[0],x[1]);
const mul=(v,c)=>v.map(x=>m(x,c));
const add=(v,w)=>v.map((x,j)=>a(x,w[j]));
const sub=(v,w)=>add(v,mul(w,f(-1)));
const vec=(x,y,z)=>[x,y,z].map(t=>f(t));
const M=[vec(0,1,0),vec(0,0,-1)];
for(let i=0;i<5;i++) M.push(sub(mul(M[i+1],f(i+2)),mul(M[i],f(2*i+1,2))));
const moments=[f(1),f(1,2),f(3,8)];
const fac=[1,1,2,6];
const h=[[],[],[f(407,96),f(-167,48),f(-5,24),f(1,12)]];
const pin=[[],[f(2),f(-4)],[1670,-316,-136,16].map(i=>f(i,64)),[-1263,-18,116,-8].map(i=>f(i,64))];
function row(weights, c, prime=false) {
  const d12=sub(M[1],M[2]),d23=sub(M[2],M[3]);
  const g=prime?sub(mul(d12,f(3)),mul(d23,f(2))):sub(mul(d12,f(2)),sub(M[0],M[1]));
  let out=mul(g,m(f(8,3),f(c)));
  for(let k=1;k<weights.length;k++) for(let j=0;j<weights[k].length;j++) {
    const w=m(weights[k][j],f(fac[j]));
    let term=[moments[k-1],f(0),f(0)],dt=vec(0,0,0);
    for(let t=0;t<=j;t++) {
      const i=k-1+t;
      term=sub(term,mul(M[i],f(1,fac[t])));
      dt=sub(dt,mul(sub(mul(M[i],f(t)),M[i+1]),f(1,fac[t])));
    }
    out=add(out,mul(prime?sub(dt,term):term,w));
  }
  return out;
}
const [u,v,w]=[row(h,1),row(h,1,true),row(pin,3)];
const minor=(i,j)=>a(m(v[i],w[j]),n(m(v[j],w[i])));
const det=a(a(m(u[0],minor(1,2)),n(m(u[1],minor(0,2)))),m(u[2],minor(0,1)));
const show=x=>x.join("/");
if(show(det)!=="-1188271/3145728") throw new Error(show(det));
console.log([u,v,w].map(row=>row.map(show))); console.log(show(det));
