import hashlib
from sympy import *
q,D,n=symbols('q D n')
K=QQ.frac_field(q);Q=K.gens[0]
from corner_upper10_basis import cc
assert hashlib.sha256(repr(cc).encode()).hexdigest()=='cbea23ac76e8d1aa714ab774021cabbce8fe60c4c383326e911b715dc54cbcd4'
L=sum((-1)**j*c*(16*q)**((j-k-1)//2)*prod(2*D+j-l for l in range(k)) for j,row in enumerate(cc,1) for k,c in enumerate(row) if c)
p=[663552*(n+2)*(n+3)*(2*n+5)*(2*n+7)*(4*n+11)*(40*n+153),-2304*(n+1)*(n+3)*(2*n+3)*(2*n+7)*(4*n+7)*(4480*n**3+38896*n**2+109408*n+100035),2*(n+1)*(n+2)*(2*n+3)*(2*n+5)*(4*n+7)*(4*n+9)*(4*n+11)*(31360*n**3+310672*n**2+1020904*n+1112883),-(n+1)*(n+2)*(n+3)*(2*n+3)*(2*n+5)*(2*n+7)*(4*n+7)*(4*n+9)*(4*n+11)*(4*n+13)*(4*n+15)*(40*n+113)]
S=sum(q**(3-j)*v.subs(n,D-j) for j,v in enumerate(p))
def ope(v):
 V=Poly(expand(v),D);return [K.from_sympy(V.nth(j)) for j in range(V.degree()+1)]
def dl(A):
 B=[Q*v.diff(Q) for v in A]+[K.zero]
 for j,v in enumerate(A):B[j+1]+=v
 return B
def rem(A,B):
 A=A[:];N=len(B); C=B[:]
 for j in range(len(A)-N+1):
  if j:C=dl(C)
  if not j:T=[C]
  else:T.append(C)
 while len(A)>=N:
  k=len(A)-N;c=A[-1]/B[-1];A=[a-c*b for a,b in zip(A,T[k])]
  while A and not A[-1]:A.pop()
 return A
c8=[-3981312*q**3*(1415577600*q**4 + 1161928704*q**3 + 1115048704*q**2 - 32148270*q - 1511895), -6*(782757789696000*q**7 + 502255992176640*q**6 + 342174974607360*q**5 - 56289104363520*q**4 + 2248937634048*q**3 + 137298928970*q**2 + 656112303*q + 913605), -3*(313103115878400*q**7 - 91979476107264*q**6 - 120073670885376*q**5 - 286625935294464*q**4 + 9714771311616*q**3 + 412260690604*q**2 + 7212450784*q + 913605), 1043677052928000*q**6 + 828006897549312*q**5 + 633024519340032*q**4 + 77146116096*q**3 - 636883138752*q**2 - 18266219818*q + 111155275, 2*(182643484262400*q**6 + 108314562134016*q**5 + 87065744375808*q**4 + 7820187561984*q**3 - 585494715456*q**2 + 12274573234*q + 21621985), 32*(1019215872000*q**5 - 512910950400*q**4 - 521181007872*q**3 + 11376969408*q**2 + 350010584*q - 12485935), -448*(79272345600*q**5 + 19022413824*q**4 + 18991159296*q**3 - 4050812112*q**2 + 9709106*q - 43505), -256*(18402508800*q**4 + 8964071424*q**3 + 4616462592*q**2 - 68033658*q - 1522675), 512*(1415577600*q**4 + 814915584*q**3 + 512940288*q**2 - 9719094*q - 304535)]
G=[K.from_sympy(t) for t in c8]
assert not rem(ope(S),G) and not rem(ope(L),G)
# To avoid a long unnormalized step, clear denominators and common polynomial
# content of the first two remainders, preserving their kernels.
def prim(v):
 l=K.field.ring.one
 for a in v:l=l.lcm(a.denom)
 V=[a.numer*l.exquo(a.denom) for a in v]
 g=K.field.ring.zero
 for c in V:g=g.gcd(c)
 return [K.from_sympy(c.exquo(g).as_expr()) for c in V]
S0,L0=ope(S),ope(L)
A=rem(S0,L0)
assert len(A)==10
assert [(v.numer.degree(),v.denom.degree()) for v in A]==[(15,9)]*4+[(14,9)]*2+[(13,9)]*2+[(12,9)]*2
A=prim(A)
B=rem(L0,A)
assert len(B)==9
assert [(v.numer.degree(),v.denom.degree()) for v in B]==[(23,22),(24,23),(24,23),(23,23),(23,23),(22,23),(22,23),(21,23),(21,23)]
B=prim(B)
assert [v.numer.degree() for v in B]==[7,7,7,6,6,5,5,4,4]
assert all(B[j]*G[-1]==G[j]*B[-1] for j in range(9))
assert not rem(A,B)


