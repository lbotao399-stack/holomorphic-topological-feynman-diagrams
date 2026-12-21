const meN=5n*(1600n+3n*111n), meD=24n*3n*1600n;
function certify(adv,u,v){
 const m=26200n-2n*adv;
 if(17n*m*4n*meD*v<=3n*meN*u*40n*1000000n)throw Error("gap");
}
certify(7991n,17n,250n);certify(8715n,59n,1000n);
