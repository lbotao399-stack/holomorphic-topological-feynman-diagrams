from pathlib import Path
src=Path('base.py').read_text().split('def sign(')[0]
sub={
"RR,KK,PP=ring('kk,pp',s.ZZ)":"RR,ZZ,KK,PP=ring('zz,kk,pp',s.ZZ)",
"Z0=F(5,6)":"Z0=F(5,6); Z1=Z0+F(1,12000)",
"qlo,qhi=(1+Z0)*k0,(1+Z0)*k1":"qlo,qhi=(1+Z0)*k0,(1+Z1)*k1",
"Uz=[s.Poly(u.as_expr().subs(z,s.Rational(Z0)),x,k) for u in U]":"Uz=[s.Poly(u.as_expr(),x,z,k) for u in U]",
"dq=(11*dn//6)*KK-int(q0*dn)":"dq=dn*(1+ZZ)*KK-int(q0*dn)",
"for (ix,ik),v in u.terms():\n  Poly+=part(ix,j0)*int(v*du)*KK**ik":"for (ix,iz,ik),v in u.terms():\n  Poly+=part(ix,j0)*int(v*du)*ZZ**iz*KK**ik"
}
for a,b in sub.items():
 assert src.count(a)==1,a
 src=src.replace(a,b)
exec(src)
Vz=[s.Poly((1+z)*s.diff(u.as_expr(),z)-k*s.diff(u.as_expr(),k),x,z,k) for u in U]
assert Z1<1 and k1<1 and Z0>0 and max(v.degree(x) for v in Vz)<=nx and max(v.degree(k) for v in Vz)<=5
duV=lcm(*(int(e.q) for v in Vz for e in v.coeffs()))
normV=sum(F(abs(e)) for v in Vz for e in v.coeffs())
PolyV=RR.zero
for j0,v in enumerate(Vz):
 for (ix,iz,ik),e in v.terms():
  PolyV+=part(ix,j0)*int(e*duV)*ZZ**iz*KK**ik
fields.append(duV*KK*Poly.diff(KK)+du*PolyV)
errs.append(duV*(k1*errs[3]+normV/unorm*errs[0]))
def sign(tag,index,sg,zh,a,b,l,h):
 P=fields[index]; bd=((s.Rational(Z0),s.Rational(zh)),(s.Rational(a/(1+a)),s.Rational(b/(1+b))),(s.Rational(l-xi0),s.Rational(h-xi0)))
 deg=tuple(P.degree(g) for g in RR.gens)
 W=np.zeros(tuple(j+1 for j in deg),dtype=object)
 for ex,c in P.items():W[ex]=int(c)
 fac=SC
 for x in sorted(range(3),key=lambda z:bd[z][0]!=bd[z][1]):
  ll,hh=bd[x];T,d=transf(deg[x],ll,hh)
  if ll==hh:T=T[:1]
  W=np.moveaxis(np.tensordot(np.array(T,dtype=object),W,axes=(1,x)),0,x)
  fac*=d
 low=F(min(sg*v for v in W.flat),fac)-errs[index]
 print(tag,'floor·1e-12', (10**12*low).__floor__(),flush=True)
 assert low>0,(tag,low)
for width,need_later in ((F(1,12000),False),(F(1,20000),True)):
 zh=Z0+width
 print('START WIDTH',width,flush=True)
 sign('negative H_z combination scaled by duV',4,-1,zh,T0,T1,X0,X1)
 sign('negative H_xi at left',1,-1,zh,T0,T1,X0,X0)
 sign('positive H_xi at right',1,1,zh,T0,T1,X1,X1)
 sign('positive H_xixi',2,1,zh,T0,T1,X0,X1)
 sign('positive H_k',3,1,zh,T0,T1,X0,X1)
 sign('earlier sample stays negative',0,-1,zh,T0,T0,F(-7),F(-7))
 if need_later:
  sign('later face stays positive',0,1,zh,T1,T1,X0,X1)
  print('PASS FULL FOLD CONTINUATION',Z0,zh,flush=True)
 else:
  print('PASS EARLIER FOLD EXCLUSION IN THE PINNED PHASE BOX',Z0,zh,flush=True)
