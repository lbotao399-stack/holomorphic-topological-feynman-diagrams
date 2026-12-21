const A=(n,d=1n)=>{n=BigInt(n);d=BigInt(d);let a=n<0n?-n:n,b=d;while(b){let t=a%b;a=b;b=t}return[n/a,d/a]},S=(x,y)=>A(x[0]*y[1]+y[0]*x[1],x[1]*y[1]),N=x=>[-x[0],x[1]],D=(x,y)=>S(x,N(y)),M=(x,y)=>A(x[0]*y[0],x[1]*y[1]),Q=(x,y)=>A(x[0]*y[1],x[1]*y[0]),P=(x,n)=>A(x[0]**BigInt(n),x[1]**BigInt(n)),sum=x=>x.reduce(S,A(0)),fmt=x=>x.join("/"),eq=(a,b)=>D(a,b)[0]===0n,check=x=>{if(!x)throw Error("exact assertion")},parse=s=>{let [a,b]=s.split("/");if(b)return A(a,b);[a,b=""]=s.split(".");return A(BigInt(a+b),10n**BigInt(b.length))};
const rad=[
 [["1/2","21/16","0.00007893318052759787","0.00008148319085098750"]],
 [["21/16","23/16","0.000033700514538296857","0.00003370052010270757"],["23/16","3/2","0.000053581938124986935","0.00005358194480682790"]],
 [["3/2","25/16","0.00002115309491778563","0.000021153095066286534"],["25/16","13/8","0.00004236878188385244","0.00004236878207512606"],["13/8","27/16","0.00006348025692463257","0.00006348025712950021"]],
 [["27/16","7/4","0.000020878635103318574","0.00002087863510800268"],["7/4","29/16","0.00004142700290274637","0.000041427002909186606"],["29/16","15/8","0.00006157283262259774","0.00006157283262976873"]],
 [["15/8","31/16","0.00001969111883461392","0.00001969111883496225"],["31/16","2","0.00003889129933152976","0.000038891299332074085"]]
];
const E=parse("0.00001700832822806356");const pad=parse("0.0000000000000000001");
const arr=rad.flatMap(group=>group.map(([a,b,x,y],i)=>{
  if (i) check(eq(parse(a),parse(group[i-1][1])));
  const prev=i?group[i-1].slice(2).map(parse):[A(0),A(0)];
  const lo=D(D(parse(x),pad),i?S(prev[1],pad):A(0));
  const hi=D(S(parse(y),pad),i?D(prev[0],pad):A(0));
  check(D(lo,E)[0]>0n);return {a,b,lo,hi};
}));
for(let i=1;i<arr.length;i++)check(eq(parse(arr[i].a),parse(arr[i-1].b)));
check(eq(parse(arr[0].a),A(1,2))&&eq(parse(arr.at(-1).b),A(2)));
const L=parse("0.0026847160533471267774828");
const V=S(sum(arr.map(x=>x.hi)),E);const drop=D(L,V);
const beta=parse("8.49");const margin=D(L,M(beta,V));check(margin[0]>0n);
console.log(arr.map(({a,b,lo,hi})=>[a,b,Number(lo[0])/Number(lo[1]),Number(hi[0])/Number(hi[1])]));
const focus=B=>parse(B);const O=focus("0.00017167955018183797"),Pp=focus("0.00035389478935312895");const three=D(drop,M(A(4),S(O,Pp)));check(three[0]>0n);
console.log({V:fmt(V),drop:fmt(drop),margin:fmt(margin),combinedDropPlus4:fmt(three)});
