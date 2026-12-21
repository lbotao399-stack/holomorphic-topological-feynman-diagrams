
const g=(a,b)=>b?g(b,a%b):a<0n?-a:a;
const R=(n,d=1)=>{n=BigInt(n);d=BigInt(d);let k=g(n,d);return [n/k,d/k]};
const add=(a,b)=>R(a[0]*b[1]+a[1]*b[0],a[1]*b[1]),mul=(a,b)=>R(a[0]*b[0],a[1]*b[1]),div=(a,b)=>R(a[0]*b[1],a[1]*b[0]);
const pow=(a,k)=>R(a[0]**BigInt(k),a[1]**BigInt(k)),lt=(a,b)=>a[0]*b[1]<a[1]*b[0];
function chk(a,b,s){if(!lt(a,b))throw Error(s);}
const pi=R(22,7), rad=R(1,40);
chk(mul(rad,add(R(1),div(rad,R(4)))),pow(R(16,100),2),"inverse sqrt");
chk(mul(mul(R(105,100),R(3,8)),mul(R(227,128),pi)),R(22,10),"Gaussian ear");
chk(mul(mul(R(22,10),R(5,4)),R(13,10)),R(36,10),"minus ear");
chk(mul(pow(mul(R(13,8),pi),2),R(2)),pow(R(35,10),4),"plus far");
chk(mul(R(5,4),add(mul(R(58,10),R(54,10)),add(R(13),div(R(472,10),R(5))))),R(100),"uniform bound");
chk(div(R(100),R(37,1000)),pow(R(27,10),8),"left log");
chk(div(R(100),R(19,100000)),pow(R(27,10),14),"right log");
chk(div(R(1,90),R(65,81)),R(14,1000),"left coordinate");
chk(pow(R(436,100000),2),mul(R(16),div(R(169,10000000000),R(14,1000))),"combined weights");
chk(R(22),mul(R(5100),R(436,100000)),"zero count");
console.log("two-anchor numerical guards PASS");