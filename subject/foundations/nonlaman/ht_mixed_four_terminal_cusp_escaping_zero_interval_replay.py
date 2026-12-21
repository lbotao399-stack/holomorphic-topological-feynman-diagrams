from fractions import Fraction as F
lo,hi=F(21244827022013,43980465111040),F(424896540440263,879609302220800)
def pos(x):return x if isinstance(x,tuple) else (F(x),F(x))
def add(a,b):
 a,b=pos(a),pos(b);return a[0]+b[0],a[1]+b[1]
def neg(a):
 a=pos(a);return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
 a,b=pos(a),pos(b);v=[x*y for x in a for y in b];return min(v),max(v)
def div(a,b):
 b=pos(b);assert b[0]>0;return mul(a,(1/b[1],1/b[0]))
def sq(a):return mul(a,a)
def series(q,N=180):
 a=F(1); D=M=Dq=Mq=F(0)
 for n in range(N+1):
  b=a*F(2*n+1,2*n+2)
  D+=a;M+=b;Dq+=n*a/q;Mq+=n*b/q
  a*=q*F(2*n+1,2*n+2)**2
 tail=a/(1-q)
 dtail=a/q*((N+1)/(1-q)+q/(1-q)**2)
 return (D,M,Dq,Mq),(D+tail,M+tail,Dq+dtail,Mq+dtail)
q0=3*lo/(1+2*lo);q1=3*hi/(1+2*hi)
(D,M,Dq,Mq)=tuple(zip(series(q0)[0],series(q1)[1]))
tau=(lo,hi); B=sub(add(mul(32,sq(tau)),mul(26,tau)),15)
tp=mul(div(sub(mul(Mq,D),mul(M,Dq)),sq(D)),div(3,sq(add(1,mul(2,tau)))))
rp=div(add(sub(mul(504,tau),mul(424,sq(tau))),6),sq(B))
root=(F(258157362187,10**12),F(258157362189,10**12))
assert root[0]**2<1-4*hi**2 and root[1]**2>1-4*lo**2
norm=div(D,mul(32,mul(sub(1,tau),mul(sub(1,mul(2,tau)),root))))
cross=mul(mul(norm,B),sub(tp,rp))
assert F(-272920146,10**6)<cross[0]<cross[1]<F(-272920144,10**6)
print("C' certified in (-272.920146,-272.920144)")

# Machin identity pi=16 arctan(1/5)-4 arctan(1/239), alternating tails.
def atan_bracket(q,n=25):
 v=sum((-1)**k*q**(2*k+1)/F(2*k+1) for k in range(n))
 w=v+(-1)**n*q**(2*n+1)/F(2*n+1)
 return min(v,w),max(v,w)
pi=sub(mul(16,atan_bracket(F(1,5))),mul(4,atan_bracket(F(1,239))))
K2=div(16,mul(9,mul(pi,sub(1,mul(4,sq(tau))))))
lim=div(K2,sq(neg(cross)))
assert F(2913931145,10**9)**2 < K2[0] < K2[1] < F(2913931146,10**9)**2
assert F(113995414,10**12)<lim[0]<lim[1]<F(113995416,10**12)
print("K certified in (2.913931145,2.913931146)")
print("delta^2 s escape limit in (0.000113995414,0.000113995416)")

