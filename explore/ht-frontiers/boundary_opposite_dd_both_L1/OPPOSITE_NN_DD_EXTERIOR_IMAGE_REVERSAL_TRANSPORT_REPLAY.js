// The proof note supplies the singleton-face reduction; this replays parity and the surviving exterior character only.
const edges=[[0,1],[0,2],[0,3],[1,2],[1,3],[2,3],[0,4],[4,1],[6,5],[5,0],[6,0]];
const P=(a,b,g,e,z)=>[-a*b*e,a*g,-b*g,a,b,g,e,e,-z,-z,z];
function parity(label){
 for(let k=0;k<6;k++){let product=1,out=0;for(let i=0;i<edges.length;i++){let [a,b]=edges[i];if(a===k)out++;if(a===k||b===k)product*=label[i];}
 if(product!==(-1)**(out+1))throw Error("integrated vertex parity "+k);}
}
let count=0;
for(let a of [-1,1])for(let b of [-1,1])for(let g of [-1,1])for(let e of [-1,1])for(let z of [-1,1]){let x=P(a,b,g,e,z),y=P(a,b,g,e,-z);parity(x);parity(y);count++;
 for(let i=0;i<8;i++)if(x[i]!==y[i])throw Error("old graph changed");
 for(let low of [8,9]){let high=[8,9,10].filter(j=>j!==low);
  for(let reflected of high)if(x[reflected]!==-y[reflected])throw Error("outer surviving phase failed");
 }}
if(count!==32)throw Error("census");
console.log("32 parity assignments and all exterior reversal characters verified.");
