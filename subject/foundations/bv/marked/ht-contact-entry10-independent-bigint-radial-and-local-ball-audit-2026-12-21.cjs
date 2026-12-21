const text = console.log;
const A=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let a=n<0n?-n:n,b=d;while(b){let t=a%b;a=b;b=t}return[n/a,d/a]},S=(x,y)=>A(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>[-x[0],x[1]],D=(x,y)=>S(x,N(y)),M=(x,y)=>A(x[0]*y[0],x[1]*y[1]),Q=(x,y)=>A(x[0]*y[1],x[1]*y[0]),P=(x,n)=>A(x[0]**BigInt(n),x[1]**BigInt(n)),sum=x=>x.reduce(S,A(0)),fmt=x=>x.join("/"),eq=(a,b)=>D(a,b)[0]===0n,check=x=>{if(!x)throw Error("exact assertion")},parse=s=>{let [a,b]=s.split("/");if(b)return A(a,b);[a,b=""]=s.split(".");return A(BigInt(a+b),10n**BigInt(b.length))};
// Larger-v domain first: re-parenthesization of all signed prefix receipts.
const bins=[["0.00007893318052759786","0.00008148319085098751"],["0.000053581938124986934","0.00005358194480682791"],["0.00006348025692463256","0.00006348025712950022"],["0.00006157283262259773","0.00006157283262976874"],["0.00003889129933152975","0.00003889129933207409"]];
const u=[A("3780925150817444623","10000000000000000000000"),A("1900430622199817263","5000000000000000000000")];
const T=A("1700832822806356","100000000000000000000");
const oldNN=[D(S(parse("0.0003468685826470044"),parse("0.0002215647628359292")),parse("0.00014835850971362180")),S(S(parse("0.0004113217782748052"),parse("0.0003739038280495890")),parse("0.00014835850971362180"))];
const fallback=[A("764764748353566512879","312500000000000000000000"),A("30892568023754994276029","10000000000000000000000000")];
const global=bins[0].map((_,i)=>sum([fallback[i],i?A(0):parse("-0.00000000000000000000003"),N(oldNN[i]),u[i],i?T:N(T),...bins.map(bin=>parse(bin[i]))]));
check(eq(global[0],parse("0.0026847160533471267774828")));check(eq(global[1],A("28517766637546689102029","10000000000000000000000000")));
const wid=D(global[1],global[0]);check(D(global[0],M(A(10),wid))[0]>0n);text({global:global.map(fmt),widthRelativeToLower:fmt(Q(wid,global[0]))});
// Independent rectangle + diagonal triangle radial moment decomposition checks geometry.
const cuts=["1/2","21/16","3/2","27/16","15/8","2"].map(parse);
const integ=(lo,hi,k)=>Q(D(P(hi,k+1),P(lo,k+1)),A(k+1));
function tri(lo,hi,p,q){return Q(D(integ(lo,hi,p+q+1),M(P(lo,p+1),integ(lo,hi,q))),A(p+1));}
for(let p=0;p<=8;p++)for(let q=0;q<=8;q++){
 let rows=[];for(let j=0;j<cuts.length-1;j++){rows.push(tri(cuts[j],cuts[j+1],p,q));for(let i=0;i<j;i++)rows.push(M(integ(cuts[i],cuts[i+1],p),integ(cuts[j],cuts[j+1],q)));}
 check(eq(sum(rows),tri(cuts[0],cuts.at(-1),p,q)));}
text("81 alternative polynomial radial partition moments agree exactly.");
const balls={"origin":{"R":"33/250","s":"9/16","e":"66047768122/100000000000000000000","d":5,"p":"-3494261175781472022863738603/2844245472891873026030810903347200000","display":["-0.0000000018890148131535172","-0.0000000005680594507135171"],"c":["-442688/52093125","49096/3472875","2105866012/36100535625","-12960894376/238263535125","-607221137344/56786142538125","11613592837282/124929513583875","-1494659744481674/8120418382951875","9789578691087044/35188479659458125","-2016034466793398351/5383837387897093125","362398764670894664/769119626842441875"]},"marker":{"R":"65/512","s":"7/16","e":"21998405341028/100000000000000000000","d":4,"p":"-1815127561534164353166043/6964225658880024451114598400000","display":["-0.00000048062000210612830","-0.00000004065189528556825"],"c":["-10391552/52093125","9249536/12733875","-461611648/445685625","551792168/573024375","-10802595504944/13104494431875","1140175105936/1456054936875","-6338450044357568/8120418382951875","590234242120168/738219852995625","-87339026989036544/105565438978374375","21028013200030852/24361255148855625"]}};
for(const [name,b] of Object.entries(balls)){
 const R=parse(b.R),s=parse(b.s),e=parse(b.e),q0=A(1,8),d=b.d,coeff=b.c.map((x,k)=>Q(parse(x),A(32*(k+d))));
 const poly=r=>sum(coeff.map((a,k)=>M(a,P(r,k))));
 const cauchy=r=>M(Q(e,P(q0,d)),M(P(Q(r,q0),10),Q(D(A(1),Q(q0,s)),D(A(1),Q(r,s)))));
 const derivativeLower=sum(coeff.map((a,k)=>!k?A(0):M(M(A(k),a),k===1?A(1):a[0]<0n?P(R,k-1):A(0))));
 check(derivativeLower[0]>0n);
 const cap=S(poly(R),cauchy(R));
 check(cap[0]<0n);check(eq(M(poly(q0),P(q0,d)),parse(b.p)));
 const raw=[D(parse(b.p),e),S(parse(b.p),e)];check(raw[1][0]<0n);
 const displayed=b.display.map(parse);check(D(raw[0],displayed[0])[0]>=0n&&D(displayed[1],raw[1])[0]>=0n);
 text({name,derivativeLower:fmt(derivativeLower),cap:fmt(cap),capDecimal:Number(cap[0])/Number(cap[1]),raw:raw.map(fmt)});
}
function bin(s){const b=new DataView(new ArrayBuffer(8));b.setFloat64(0,Number(s));const z=b.getBigUint64(0),e=Number((z>>52n)&2047n)-1023-52,m=(1n<<52n)|(z&((1n<<52n)-1n)),n=(z>>63n)?-m:m;return e>=0?A(n<<BigInt(e)):A(n,1n<<BigInt(-e));}
const tests=[
["0.00032714051249014035","0.00032714051249014034",1],["0.00043103812703156757","0.00043103812703156758",-1],
["-0.00005014818607456434","-0.00005014818607456433",-1],["0.00005175581932108353","0.00005175581932108352",1],
["0.0000008038165170397924","0.0000008038165170397923",1],["0.0000008038167294793925","0.0000008038167294793926",-1],
["0.00007893318052759787","0.00007893318052759786",1],["0.00008148319085098750","0.00008148319085098751",-1],
["5.3581938124986935e-05","0.000053581938124986934",1],["5.35819448068279e-05","0.00005358194480682791",-1],
["6.348025692463257e-05","0.00006348025692463256",1],["6.348025712950021e-05","0.00006348025712950022",-1],
["6.157283262259774e-05","0.00006157283262259773",1],["6.157283262976873e-05","0.00006157283262976874",-1],
["3.889129933152976e-05","0.00003889129933152975",1],["3.8891299332074085e-05","0.00003889129933207409",-1]];
for(const [a,b,d] of tests)check(D(bin(a),parse(b))[0]*BigInt(d)>=0n);text("All 16 signed NN raw binary64 boundaries are outward, including inward subtraction of the superseded edge row.");

