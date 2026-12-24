from mpmath import iv
from math import factorial
iv.dps=34
def R(x):return iv.mpf(x)
def hull(x,y):return R([x.a,y.b])
def epp(T,p):
 x=T**(-R(1)/2);u=1/T
 # erf(x), alternating and uniform x^2<=2.001 from domain.
 b=R(0)
 for j in range(36,-1,-1):b=b*u+R((-1)**j)/(factorial(j)*(2*j+1))
 erf=2*x*b/iv.sqrt(iv.pi)+R(['-1e-30','1e-30'])
 mid=iv.exp(u)*iv.sqrt(iv.pi/T)*(1-erf)
 return mid if p==-.5 else (2*(1-mid)/T if p==-1.5 else 1+T*mid/2)
def seq(T,p,N):
 g=[epp(T,p)]; g.append((p+1-1/T)*g[0]+1/T)
 for k in range(1,N):g.append((k+p+1-1/T)*g[k]+k*g[k-1]/T)
 return g
def allmom(T,p,N):
 l=seq(R(T.a),p,N);h=seq(R(T.b),p,N)
 return [hull(y,x) if p<0 else hull(x,y) for x,y in zip(l,h)]
def Dint(T):
 q=[(9*T+2)/(6*T),-(780*T**3-2325*T**2-311*T+22)/(24*T*T),(65520*T**5-474200*T**4+897009*T**3+68718*T*T-2909*T+246)/(64*T**3)]
 p=[0,-4*(7*T+4)/(63*T**3),8*(1155*T**3+803*T*T+484*T+304)/(3465*T**5)]
 C=[[0,R(2)/3],[0,(13-8*T)/3,-2*(5*T*T-T-15)/3,-(16*T*T-34*T-5)/3,2*T],[0,-4*(T-2)*(14*T-23),-(280*T**3-1138*T**2+1247*T-197)/2,-(980*T**4-5440*T**3+7691*T*T-352*T-2659)/12,(560*T**4-976*T**3-1891*T*T+2855*T+392)/6,(160*T**4-968*T**3+875*T*T+596*T+21)/4,-4*T*(24*T*T-62*T-9)/3,20*T*T/3]]
 out=[]
 for n in range(3):
  mm=allmom(T,.5-n,len(C[n])-1)
  out.append((iv.sqrt(iv.pi*T)*q[n]+iv.e*sum(c*g for c,g in zip(C[n],mm)))/iv.sqrt(2))
 return out
def Jint(T):
 L=[-(21*T+2)/(6*T),-(780*T**3+929*T*T+81*T+14)/(8*T*T),-(199920*T**5+651000*T**4+699513*T**3+37354*T*T+3035*T+510)/(64*T**3)]
 Q=[-(3*T*T+4*T+4)/(6*T**(R(5)/2)),-(180*T**6+303*T**5+213*T**4+48*T**3+152*T*T-48*T+16)/(24*T**(R(11)/2)),-(25200*T**10+120600*T**9+212913*T**8+161712*T**7+69651*T**6+48108*T**5-13460*T**4+7520*T**3+208*T*T-320*T+64)/(192*T**(R(17)/2))]
 return [iv.sqrt(iv.pi)/2**(R(3)/2)*(l/iv.sqrt(T)+q*iv.exp(3-1/T)) for l,q in zip(L,Q)]
def dsum(n):
 D=[R(0)]*3; J=[R(0)]*3
 for i in range(n):
  x=iv.pi/2*R([i,i+1])/n; th=iv.sin(x)**2
  d=Dint((1+th)/2);j=Jint(1-th/2)
  D=[a+2*th*b for a,b in zip(D,d)]
  J=[a+2*th*(1-th)*b for a,b in zip(J,j)]
 return [[x*iv.pi/(2*n) for x in l] for l in [D,J]]
def sint(M,B):
 v=B-M*M;L=M*M;g=iv.expm1(M)/M;g1=(iv.exp(M)-g)/M;g2=(iv.exp(M)-2*g1)/M
 G=[g,g1,g2];J=[2*iv.exp(M)-z for z in G]
 k1=-M*v;k2=-M*v*L
 def pref(a,b,p,q):
  return [1,p*a+q*b,p*(p-1)*a*a/2+p*q*a*b+q*(q-1)*b*b/2]
 C=pref(-B,-L,R(3)/2,-R(5)/2);K=pref(-B,-L,-R(1)/2,-R(3)/2)
 def coeff(a,g,n):
  return [a[0]*g[0],a[1]*g[0]+a[0]*g[1]*k1,a[2]*g[0]+(a[1]*k1+a[0]*k2)*g[1]+a[0]*g[2]*k1*k1/2][n]
 return [(-1)**n*(R(4*n*n-8*n+3)/3*coeff(C,G,n-1)-coeff(K,J,n-1)/3) for n in [1,2,3]]
def ssum(n):
 out=[R(0)]*3
 for i in range(n):
  p=(R([i,i+1])/n)**2;w=2*p*(1-p)
  for j in range(n):
   th=iv.pi/2*R([j,j+1])/n;z=iv.sin(th)**2
   # stable forms preserving positivity
   M=p+(1-p)*(3-z);B=p+(1-p)*(9-5*z)
   vals=sint(M,B)
   out=[a+w*2*z*b for a,b in zip(out,vals)]
 return [x*iv.pi/(2*n*n) for x in out]
D,J=dsum(512)
print('DJ',D,J,flush=True)
c0=D[1]*J[2]-D[2]*J[1]
c1=D[2]*J[0]-D[0]*J[2]
c2=D[0]*J[1]-D[1]*J[0]
print('cofactors',c0,c1,c2,c0-313*c2,flush=True)
assert c0.a>0 and c1.b<0 and c2.a>0 and (c0-313*c2).a>0
