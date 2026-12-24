// Rational guards for the sector and the common scalar layer; no quadrature.
const Q=(a,b=1)=>[BigInt(a),BigInt(b)], A=([a,b],[c,d])=>[a*d+c*b,b*d], M=([a,b],[c,d])=>[a*c,b*d], D=([a,b],[c,d])=>[a*d,b*c], lt=([a,b],[c,d])=>a*d<c*b;
const neg=([a,b])=>[-a,b], sq=x=>M(x,x);
const ok=(x,t)=>{if(!x)throw Error(t)};
const tRe2=A(sq(Q(4,5)),neg(sq(Q(1,5)))), tNorm2=sq(Q(6,5));
ok(!lt(tRe2,Q(3,5)) && lt(Q(1,4),D(tRe2,sq(tNorm2))),"sector reciprocal lower");
ok(!lt(Q(4),M(Q(2),D(Q(6,5),tRe2))) && lt(A(Q(32),D(tNorm2,tRe2)),Q(35)),"cross constants");
let f=1n, em=Q(0), integ=Q(0), el,eu,il,iu;
for(let n=0;n<=12;n++){
 if(n)f*=BigInt(n);const s=BigInt((-1)**n);
 em=A(em,Q(s,f));integ=A(integ,Q(s,f*BigInt(2*n+1)));
 if(n===11){el=em;il=integ;}if(n===12){eu=em;iu=integ;}
}
const lower=A(M(Q(-2),eu),M(Q(-4),iu)),upper=A(M(Q(-2),el),M(Q(-4),il));
ok(lt(Q(-3724,1000),lower)&&lt(upper,Q(-3722,1000)),"real common layer scalar");
console.log("exact sector constants and layer scalar enclosure passed");