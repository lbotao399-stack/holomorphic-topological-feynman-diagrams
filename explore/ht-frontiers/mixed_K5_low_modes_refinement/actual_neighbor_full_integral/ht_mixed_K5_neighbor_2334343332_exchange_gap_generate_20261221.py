"""Canonical positive mode-zero arithmetic-geometric gap lower, actual neighbor."""
from pathlib import Path
from hashlib import sha256
import sys
p=Path(__file__).resolve().parent/'ht_mixed_K5_directed_spectral_lower_exact_beta_weighted_20261221.cjs'
b=p.read_bytes();assert sha256(b).hexdigest()=='4bdfae984ec0fa76ae7ed6fdf49010c837535574c16890b957b468fbd294eda0'
s=b.decode();g=int(sys.argv[2]);assert g in (1,2)
changes={
 'const X=siteData.map(x=>x.out), L=B0*B0, modes=[];':'const X=siteData.map(x=>x.out), L=B0*B0, modes=[], side=B0;',
 'const res=A(M(C(4),M(rt(pi),A(O,V(m(pi),C(6))))),M(C(256),M(M(pi,rt(pi)),C(total))));':'const res=M(C(256),M(M(pi,rt(pi)),C(total)));',
 'NM<1||B0>36||B0*J0>480||NM>4':'NM!==1||B0>20||B0*J0>220',
}
if g==1:
 changes['    T[h++]=g;']='''    // Canonical A vs B (exchange y,u) first-square lower.
    if(i===1){
      const j0=Math.floor(h/L),k0=h%L;
      const ay=Math.floor(j0/side),au=Math.floor(k0/side);
      const n0=au*(side-ay-1),d0=(side-au)*(ay+1);
      g=n0>d0? Math.max(0,M(C(g),M(C(.5),m(V(C(n0-d0),C(n0)))))[0]):0;
    }
    T[h++]=g;'''
else:
 changes['[[3,1],[3,2],[1,4]]']='[[3,1],[3,2],[2,3]]'
 changes['    T[h++]=g;']='''    // Pair gap e^(-s_y)(e^(s_y)-e^(s_x))^2 / 2; e^(-s_u) is in site u.
    if(i===0){
      const i0=Math.floor(h/L),j0=h%L;
      const ax=Math.floor(i0/side),ay=Math.floor(j0/side);
      if(ay+1===side)g=0;
      else {
        const yl=V(C(ay),C(side-ay)),yh=V(C(ay+1),C(side-ay-1)),xl=V(C(ax),C(side-ax));
        const gapY=ax+1===side?0:B(yl,V(C(ax+1),C(side-ax-1)))[0];
        const gapX=B(xl,yh)[0];
        const gap=Math.max(0,gapX,gapY);
        g=gap===0?0:Math.max(0,M(C(g),V(M(C(.5),m(C(gap))),yh))[0]);
      }
    }
    T[h++]=g;'''
for x,y in changes.items():assert s.count(x)==1,x;s=s.replace(x,y)
Path(sys.argv[1]).write_text(s)
