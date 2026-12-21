from math import lcm
R=[max(2,3*rk[P]-P.bit_count()-rk[cyc[P]]) for P in range(full)]
L=lcm(*[F(2*d,2*d-3*w).denominator for d in range(2,29) for w in [1,2] if 2*d>3*w])
S=[0,0,0,0]; maxima=[]
for l,k,M,N0 in witness[0]:
 for l2,k2,M2,N2 in witness[1]:
  if k==k2:continue
  D=[None]*full; D[0]=[1,0,0,0]
  out=[0]*4
  for P in range(1,full):
   w=int(P&M==M and not P&N0)+int(P&M2==M2 and not P&N2)
   prev=[0]*4
   q=P
   while q:
    e=q&-q;q^=e
    of=D[P^e]
    for j in range(4):prev[j]=max(prev[j],of[j])
   critical=w==2 and R[P]==3
   d=4 if critical else R[P]
   a=int(L*F(2*d,2*d-3*w)) if w else L
   dst=[x*a for x in prev]
   if critical:
    for j in range(1,4):dst[j]=max(dst[j],prev[j-1]*L)
   D[P]=dst
   if P.bit_count()==12:
    for j in range(4):out[j]=max(out[j],dst[j])
  maxima.append([F(x,L**12) for x in out])
  for j in range(4):S[j]+=out[j]
print(L,[F(x,L**12) for x in S], [float(F(x,L**12)) for x in S])
for k in [14,16,18,20]:
 y=F(7*k,2); ps=[1,1,1+y,1+y+y*y/2]
 C=sum(max(d[j]*ps[j] for j in range(4)) for d in maxima)
 err=1184000000000*3*F(1,10**(3*k//2))*C
 assert err < {14:F(1,20),16:F(64,10**6),18:F(81,10**9),20:F(1,10**10)}[k]
 print('tau',k,'profile',float(C),'err',float(err))

