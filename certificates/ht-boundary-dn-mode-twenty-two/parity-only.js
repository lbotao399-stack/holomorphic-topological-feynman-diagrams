const {P,legacyP,clearPlan,Q,eq}=require('./ht-dn-native-three-table.js');
const points=[[0,1],[0,4],[3,2],[7,6],[12,7],[24,23],[44,25],[44,47]];
const anchor=Q(3,4);
if(!eq(P(0,1),anchor)||!eq(legacyP(0,1),anchor))
 throw Error("manually summed P(0,1) = 3/4 anchor failed");
for(const [k,s] of points) {
 const p=P(k,s),q=legacyP(k,s);
 if(!eq(p,q))throw Error("exact legacy parity failed at "+k+","+s);
 console.log(k,s,p.map(String).join('/'));
 clearPlan(k);
}
console.log("PASS eight exact parity points including P(0,1)=3/4");
