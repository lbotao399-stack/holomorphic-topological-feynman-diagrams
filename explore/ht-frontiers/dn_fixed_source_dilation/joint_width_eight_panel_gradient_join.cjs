
'use strict';
const R=(a,b=1n)=>[BigInt(a),BigInt(b)],A=(a,b)=>R(a[0]*b[1]+b[0]*a[1],a[1]*b[1]),M=(a,b)=>R(a[0]*b[0],a[1]*b[1]),S=(a,b)=>A(a,R(-b[0],b[1])),lt=(a,b)=>a[0]*b[1]<b[0]*a[1];
const dec=x=>{const [a,b]=x.split('.');return R(BigInt(a+b),10n**BigInt(b.length));};
const lo=['.02796028366400','.02563308643290','.02337409597940','.02117554305961','.01903327284090','.01693390782811','.01490565533676','.01292668032175'].map(dec);
const hi=['.19723947254476','.19345318601646','.18977939517920','.18621098948041','.18275454531477','.17940992205633','.17614676038171','.17298375821524'].map(dec);
const weakOmit=dec('.00561'),sharpOmit=dec('.004510761702'),term=dec('.006726862376'),pad=A(sharpOmit,term);
const a=R(25,16),b=R(500,313),dw=R(175,40064),lf=R(3,40),rf=R(1003,1000),L=A(a,M(dw,A(R(1),lf))),U=A(a,M(dw,R(6)));
const hessMin=lo.map(x=>S(x,weakOmit)).reduce((a,b)=>lt(a,b)?a:b);
const physHi=hi.map(x=>A(x,pad)),hessMax=physHi.reduce((a,b)=>lt(a,b)?b:a);
const leftGrad=S(M(dw,A(physHi[0],M(lf,physHi[1]))),dec('.0009825'));
const rightGrad=S(dec('.00163053'),M(dw,A(physHi[6],physHi[7])));
if(!lt(dec('.00731'),hessMin)||!lt(hessMax,dec('.209'))||!lt(leftGrad,dec('-.0000048'))||!lt(dec('.0000073'),rightGrad)||!lt(M(a,rf),L)||!lt(M(U,rf),b))throw Error('one final rational join failed');
const g=(a,b)=>{while(b){let c=a%b;a=b;b=c;}return a<0n?-a:a;};
const show=x=>{let y=g(x[0],x[1]);return {num:String(x[0]/y),den:String(x[1]/y),value:Number(x[0])/Number(x[1])};};
console.log(JSON.stringify({hessMin:show(hessMin),hessMax:show(hessMax),leftGradientUpper:show(leftGrad),rightGradientLower:show(rightGrad),L:show(L),U:show(U),dilationRight:show(rf)}));