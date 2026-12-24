import hashlib, pathlib, sys
f=pathlib.Path(sys.argv[1]); raw=f.read_bytes()
assert hashlib.sha256(raw).hexdigest()=='164941b6b5f74b58fa429ab166f0a258697622ae7dc8208bedbecc2c91707dbd'
s=raw.decode()
pairs=[
 ("function angularAD(W,NX=64,ord=3){","function angularAD(W,NX=64,ord=3,marker=false){"),
 ("H=mJ(qJ(qJ(aJ(kJ(.5),th))),jac),e2=","ff=aJ(kJ(.5),th), H=mJ(marker?mJ(kJ(4),mJ(sJ(kJ(.5),th),mJ(qJ(ff),ff))):qJ(qJ(ff)),jac),e2="),
 ("function makePanel(W,NX=64,ord=3){","function makePanel(W,NX=64,ord=3,marker=false){"),
 ("const cells=angularAD(W,NX,ord),CD=M(I(227/512),PI);","const cells=angularAD(W,NX,ord,marker),CD=M(I(marker?-51/128:227/512),PI);"),
 ("const cg=A(M(I(81),PH[0]),M(I(sg),phi1)),cp=M(I(81),PH[1]),cpp=M(I(81),PH[2]),cppp=M(I(81),PH[3]),fac=M(I(-1/64),SP);","const hi=marker?-108:81,lo=marker?4:1,cg=A(M(I(hi),PH[0]),M(I(lo*sg),phi1)),cp=M(I(hi),PH[1]),cpp=M(I(hi),PH[2]),cppp=M(I(hi),PH[3]),fac=M(I(-1/64),SP);"),
 ("function primitiveAlternative(W,V){","function primitiveAlternative(W,V,marker=false){"),
 ("result[0][0]=M(I(227/512),PI);","result[0][0]=M(I(marker?-51/128:227/512),PI);"),
 ("const C=Phi.map((a,j)=>j===0?A(M(I(81),a),M(I(s),phi1)):M(I(81),a));","const hi=marker?-108:81,lo=marker?4:1,C=Phi.map((a,j)=>j===0?A(M(I(hi),a),M(I(lo*s),phi1)):M(I(hi),a));"),
 ("for(const w of [25/16,500/313])for(const v of [0,.5,2,128]){","for(const marker of [false,true])for(const w of [25/16,500/313])for(const v of [0,.5,2,128]){"),
 ("newer=makePanel(W,1).integrate(V,true),alt=primitiveAlternative(W,V);","newer=makePanel(W,1,3,marker).integrate(V,true),alt=primitiveAlternative(W,V,marker);"),
 ("if(v===0&&r===3&&k===0){","if(!marker&&v===0&&r===3&&k===0){"),
 ("const width0=R(25n,16n),deltaW=M(S(R(500n,313n),width0),R(1n,8n)),w0=A(width0,M(I(panelIndex),deltaW)),w1=A(width0,M(I(panelIndex+1),deltaW)),w=U(w0,w1)","const w0=R(6281n,4000n),w1=R(12661n,8000n),w=U(w0,w1)"),
 ("const W=t===0?w:wm,ord=t===0?3:2","const W=t===0?w:wm,ord=t===0?2:1"),
 ("const dw=Fb(S(w,wm)), pwide=angular.makePanel(Fb(w),48), pm=angular.makePanel(Fb(wm),96,2);","const dw=Fb(S(w,wm)), pwide=angular.makePanel(Fb(w),48,2,true), pm=angular.makePanel(Fb(wm),96,2,true);"),
 ("const sanity=pwide.integrate(ii(0),true)[3][0];if(sanity[1]>=0)throw Error(\"primitive width-third at v=0 missing\");","const sanity=pwide.integrate(ii(0),true)[0][0];"),
 ("return [d.map((row,i)=>i===3?row:row.map","return [d.map((row,i)=>i===2?row:row.map"),
 ("const [q,e]=contract(Table[0][t],a0,a1,2),[qc,ec]=contract(Table[1][t],b0,b1,2),[qw,ew]=contract(Table[0][t],a0,a1,3);","const [q,e]=contract(Table[0][t],a0,a1,1),[qc,ec]=contract(Table[1][t],b0,b1,1),[qw,ew]=contract(Table[0][t],a0,a1,2);"),
 ("console.log(JSON.stringify(result));","const padded=module.exports.out(result.I0[0]-.022,result.I0[1]+.022),status=padded[0]>0?'POS':padded[1]<0?'NEG':'UNRESOLVED';\nconst {logs,...summary}=result; console.log(JSON.stringify({...summary,padded,status}));if(status==='UNRESOLVED')process.exitCode=2;"),
]
for a,b in pairs:
 assert s.count(a)==1,(a,s.count(a));s=s.replace(a,b)
checks="""
for(let th=0n;th<=16n;th++){
 const e=8n-th,p=a=>(16n+a*e)**4n;
 if(p(-3n)-8n*p(-2n)+8n*p(0n)-p(1n)!==12n*4n*e*(16n-e)**3n)throw Error('exact marker polynomial derivative');
}
"""
s=s.replace("const primalCheck=primitiveFixtures();",checks+"\nconst primalCheck=primitiveFixtures();",1)
print(s,end='')
