const m=(a,n)=>((a%n)+n)%n;
function data(x,X,y,Y){
  const d=x*Y-X*y,P=x*X,S=x*x+X*X,D=X*X-x*x,B=x**4n+X**4n;
  const W0=x*y+X*Y,W1=x*Y+X*y,U0=5n*S+8n*W0,U1=10n*P+8n*W1;
  const A=(x+y)*(x+2n*y)-(X+Y)*(X+2n*Y);
  const f=[d*(3n*S*U0+4n*P*P),52n*P*P*A-3n*d*S*U1,-4n*P*P*d,-52n*P*P*A];
  const E=e=>(X-e*x)*(5n*(X-e*x)+8n*(Y-e*y));
  return {d,P,S,D,B,W0,W1,U0,U1,f,E};
}
const assert=(b)=>{if(!b)throw Error('failed')};
const F=(z,t)=>z.f.reduce((a,c,i)=>a+c*t**BigInt(i),0n);
const val=(a,p)=>{let k=0;while(a && !(a%p)){a/=p;k++}return a?k:Infinity};
for(let x=1n;x<9n;x++)for(let X=x+1n;X<12n;X++)for(let y=-7n;y<=7n;y++)for(let Y=-7n;Y<=7n;Y++){
  const z=data(x,X,y,Y);
  if(z.d*z.d!==1n)continue;
  for(const e of [-1n,1n]){
    assert(F(z,e)===3n*z.d*z.S*z.E(e));
    for(const t of [-2n,0n,2n]){
      const C=z.S-2n*z.P*t,U=z.U0-z.U1*t;
      assert(z.E(e)*C===U*(X-e*x)**2n+8n*z.d*z.D*(e-t));
    }
  }
  if(m(x+X,2n))assert(z.f.map(a=>m(a,2n)).join(',')==='1,0,0,0');
}
const z0=data(3n,11n,-2n,-7n); assert(z0.d===1n && !z0.E(1n));
const z2=data(1n,7n,0n,1n);
assert(val(63n+1n,2n)===6 && val(F(z2,63n)-F(z2,-1n),2n)===8);
assert(val(z2.E(-1n),2n)===7 && val(z2.E(1n),2n)>=2);
const p=13n,t=14n,pk=p**4n;
let found=false;
for(let j=0n;j<pk;j++){
  const z=data(2n,3n,1n+2n*j,2n+3n*j), N=z.S-2n*z.P*t, U=z.U0-z.U1*t;
  const R=9n*z.B*N*U+8n*z.P**4n*(1n-t*t)**2n;
  if(m(R,pk))continue;
  assert(z.d===1n && val(z.S,p)===1 && val(z.B,p)===0 && val(N,p)===0);
  assert(val(U,p)>=2 && val(z.E(1n),p)>=1 && !m(F(z,t),p));
  found=true;break;
}
assert(found);
assert(80n*2000n**2n < 81n*1993n**2n);
assert(48n*2007n < 49n*1993n);
assert(2000n*17n>50n*560n);
console.log('endpoint signs, both determinant values, mixed parity, primitive zero, p=2 and p|S replays passed');
