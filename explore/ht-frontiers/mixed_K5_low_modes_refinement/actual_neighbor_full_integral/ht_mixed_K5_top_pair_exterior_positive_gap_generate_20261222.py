from pathlib import Path
from hashlib import sha256
import sys
p=Path(__file__).resolve().parent/'ht_mixed_K5_directed_spectral_lower_exact_beta_weighted_20261221.cjs'
b=p.read_bytes(); assert sha256(b).hexdigest()=='4bdfae984ec0fa76ae7ed6fdf49010c837535574c16890b957b468fbd294eda0'
s=b.decode()
changes={
'const X=siteData.map(x=>x.out), L=B0*B0, modes=[];':'const X=siteData.map(x=>x.out), L=B0*B0, modes=[], side=B0;', 
'[[3,1],[3,2],[1,4]]':'[[2,2],[3,2],[2,3]]',
'    T[h++]=g;':'''    // Positive E-B shape weight R+1/R-2, symmetric in y and u.
    if(i===1){
      const iy=Math.floor(Math.floor(h/L)/side),iu=Math.floor((h%L)/side);
      const a=Math.min(iy,iu),b=Math.max(iy,iu);
      const num=b*(side-a-1),den=(side-b)*(a+1);
      g=num>den?Math.max(0,M(C(g),V(C((num-den)**2),C(num*den)))[0]):0;
    }
    T[h++]=g;''',
'const res=A(M(C(4),M(rt(pi),A(O,V(m(pi),C(6))))),M(C(256),M(M(pi,rt(pi)),C(total))));':'const res=M(C(256),M(M(pi,rt(pi)),C(total)));',
'NM<1||B0>36||B0*J0>480||NM>4':'NM!==1||B0>24||B0*J0>240'}
for a,b in changes.items():
 assert s.count(a)==1,a
 s=s.replace(a,b)
Path(sys.argv[1]).write_text(s)
