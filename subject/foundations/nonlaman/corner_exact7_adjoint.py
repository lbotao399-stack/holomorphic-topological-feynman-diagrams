from sympy import *
from sympy.polys.matrices import DomainMatrix
q,D=symbols('q D');p=[-3981312*q**3*(1415577600*q**4 + 1161928704*q**3 + 1115048704*q**2 - 32148270*q - 1511895), -6*(782757789696000*q**7 + 502255992176640*q**6 + 342174974607360*q**5 - 56289104363520*q**4 + 2248937634048*q**3 + 137298928970*q**2 + 656112303*q + 913605), -3*(313103115878400*q**7 - 91979476107264*q**6 - 120073670885376*q**5 - 286625935294464*q**4 + 9714771311616*q**3 + 412260690604*q**2 + 7212450784*q + 913605), 1043677052928000*q**6 + 828006897549312*q**5 + 633024519340032*q**4 + 77146116096*q**3 - 636883138752*q**2 - 18266219818*q + 111155275, 2*(182643484262400*q**6 + 108314562134016*q**5 + 87065744375808*q**4 + 7820187561984*q**3 - 585494715456*q**2 + 12274573234*q + 21621985), 32*(1019215872000*q**5 - 512910950400*q**4 - 521181007872*q**3 + 11376969408*q**2 + 350010584*q - 12485935), -448*(79272345600*q**5 + 19022413824*q**4 + 18991159296*q**3 - 4050812112*q**2 + 9709106*q - 43505), -256*(18402508800*q**4 + 8964071424*q**3 + 4616462592*q**2 - 68033658*q - 1522675), 512*(1415577600*q**4 + 814915584*q**3 + 512940288*q**2 - 9719094*q - 304535)]
K=QQ.frac_field(q);Q=K.gens[0]
C=K.from_sympy(p[-1]/512)
P=[K.from_sympy(t) for t in p]
def adj(f):
 y=K.zero
 for i,a in enumerate(P):
  b=a*f
  for j in range(i):b=-Q*b.diff(Q)
  y+=b
 return y
rows=[adj(Q**(j-2)/C**2) for j in range(7)]
den=K.field.ring.one
for r in rows:den=den.lcm(r.denom)
A=[r.numer*den.exquo(r.denom) for r in rows]
M=Matrix([[r.get((j,),0) for r in A] for j in range(max(r.degree() for r in A)+1)])
DM=DomainMatrix.from_Matrix(M).convert_to(QQ)
print('den factor',factor(den.as_expr()));print('shape',M.shape,'rank',DM.rank())

ns=DM.nullspace().to_Matrix()
for v in ns.tolist():
 P0=Poly(sum(t*q**j for j,t in enumerate(v)),q);P0=P0.monic()
 print('adj numerator',factor(P0.as_expr()),flush=True)
 u=series(P0.as_expr()/q**2/(P[-1].as_expr()/512)**2,q,0,1).removeO()
 Y0,Y1,Y2=symbols('y0 y1 y2');yy=Y0+Y1*q+Y2*q**2
 B0=0
 for i in range(1,9):
  a=series(u*p[i],q,0,1).removeO(); b=yy
  for j in range(i):
   t=b
   for _ in range(i-1-j):t=q*diff(t,q)
   B0+=expand(a*t).coeff(q,0)
   a=-q*diff(a,q)
 print('Green',factor(B0),flush=True)


