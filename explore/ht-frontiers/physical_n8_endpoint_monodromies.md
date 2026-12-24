# Actual endpoint singularities of the signed eight-loop fourth-time family

This continues [the four-time genus criterion and fixture](physical_four_time_endpoint_genus.md). Let F(w) denote the signed integral over the first three positive times x,y,z at fixed fourth time w; all twelve other chart times stay fixed. Four places from the conic endpoint field are actual singularities of F, but their local types differ. This is not a proof of elliptic arithmetic, or even that the simultaneous endpoint character field is necessary for F.

**Compactification and spectral phase.** Put x_i=u_i/(1-u_i) for i=1,2,3. Let Q(w,u) be Utilde after multiplication by ∏(1-u_i), and Hc(w,u) the hafnian numerator after multiplication by ∏(1-u_i)^3. Then the signed density, apart from its common nonzero constant, is Hc(w,u)∏(1-u_i)^(1/2) Q(w,u)^(-ν) du, ν=11/2. Write Q=B(u)(w+ρ(u)); B is strictly positive on the cube because it is the multilinear interpolation of the positive w-coefficients of Utilde. The exact replay finds eight distinct real roots w_c=−ρ(c) at corners c, with Hc(w_c,c)≠0 in all eight cases. For Im w>0 the principal branch of F has the usual convergent Laplace-Fourier formula from (w+ρ)^(-ν), proportional to the finite-parameter Fourier integral in ρ with weight Hc(w,u)B(u)^(-ν)∏(1-u_i)^(1/2).

For isolation of the corner spectral contributions, ρ is submersive on each positive-dimensional open cube face. To prove this on a face with some times infinite, project the base positive-definite precision to the orthogonal complement of the columns of those infinite times (or take the corresponding leading determinant ratio); this leaves a positive-definite precision with rank-one updates by the finite free columns projected to that complement. There ρ is the reciprocal of v_wᵀ M_face⁻¹ v_w. Its partials in the finite free times are nonnegative and all vanish together only if every free column is orthogonal to M_face⁻¹ v_w. In that case the same vector solves the base linear equation without any free updates, so the reciprocal is constant on the whole face. Distinct vertex values rule that out. This also covers faces with some free times fixed at zero. At a cube corner each inward directional derivative of ρ is nonzero: along the corresponding edge the ratio is fractional-linear with positive denominator and distinct endpoints. Therefore every complementary open-face chart away from corners admits repeated Fourier integration by parts in a tangential variable (fractional boundary factors are in normal variables and unaffected). Partitioning the compact cube leaves a complete corner Fourier asymptotic and arbitrarily decaying remainder. Nonresonant corner frequencies cannot cancel a singular term at a different w_c.

**Leading types.** At corner c put v_i=u_i if c_i=0 and v_i=1-u_i otherwise, and α_i=1+c_i/2. Each local term has measure ∏v_i^(α_i−1) times a smooth nonvanishing leading amplitude. The local phase has three nonzero linear coefficients and can be straightened analytically by multiplying each coordinate by a positive local factor (write the phase minus its corner value as a sum v_i f_i(v), using integration of its gradient along the line). Its leading Fourier coefficient is the nonzero product of Γ(α_i), oriented slope powers and Hc(w_c,c), and exponent −Σα_i in frequency. Thus, approaching w_c from the upper half-plane, the leading singular power of F is Σα_i−ν. At a0 (000) this is −5/2, at d0 (110) −3/2, at a1 (001) −2, at d1 (111) −1. At a0, which is the first real threshold from w>0, all inward slopes are positive, so the same −5/2 leading term also follows directly by real scaling of the positive cube near 000. The mixed-corner claim for d0 uses the oriented Fourier phases, not real integrability through an internal zero.

**Subleading logarithms at a1 and d1.** For integer R=ν−Σα (2 or 1 respectively), the t^(-ν) local Fourier coefficient yields a log on integrating the frequency with t^(ν−1). This coefficient can be computed without expanding a conic primitive. Put Q0(v)=Q(w_c,v)=Σ ℓ_i v_i+Q_{≥2}(v). Let F0(v)=Hc(w_c,v)∏_{i:c_i=0}(1-v_i)^(1/2), retaining degree ≤R. The relevant local residue can be computed with phase Q0 rather than Q0/B: the Mellin integrand for ρ−ρ(c) introduces B^(s−ν), equal to one at s=ν, and the local simple pole at s=ν has unchanged residue. This follows equally from the local Fourier expansion of the oriented boundary distribution (Q0+i0)^(-s); off-corner submersive terms have no such Mellin pole. This argument concerns the local log coefficient at zero power; it does not claim unchanged all lower-order coefficients.

After a common nonzero phase and gamma/slope prefactor, the residue is the rational expression
Σ_{k=0}^R ((−1)^k/k!) Σ_{|p|=R+k} [v^p](F0·Q_{≥2}^k) ∏_i (α_i)_{p_i}/ℓ_i^{p_i}.
Indeed expand exp(i t Q_{≥2}) to the required orders. Each signed one-dimensional Fourier monomial has a factor i^{p_i}ℓ_i^(−p_i) relative to its leading phase, giving common i^R (−1)^k. This remains valid for negative slopes because the integer powers retain the sign. The exact replay computes rational residues modulo 1000003 (all divided quantities are units), with 748835 at a1 and 588185 at d1. Each log is therefore genuinely nonzero: the leading poles are accompanied by true logarithmic monodromy.

Conclusion: all four conic endpoint places considered previously are genuine singularities in the signed physical fibre, but only a0,d0 are shown to carry square-root monodromy; a1,d1 carry the displayed logarithmic monodromy. This neither proves nor assumes the full ratio field with both endpoint radical characters survives, and gives no arithmetic necessity at the real integrated value.

```python
from itertools import combinations
from functools import lru_cache
import sympy as S
from htk.graph import Graph
E=sorted({(0,1),(1,2),(2,3),(3,4),(0,4),(5,6),(6,7),(1,5),(3,5),(0,6),(2,6),(1,7),(4,7),(0,8),(8,9),(1,9),(5,8),(4,9)}-{(0,1),(3,4)})+[(3,4)]
A={0,1,2,3,8,9}
I=[e for e,(u,v) in enumerate(E) if (u in A)==(v in A)]
J=[e for e in range(len(E)) if e not in I]
B=S.Matrix(Graph(10,E).incidence()); C=S.Matrix(Graph(10,E).cycle_matrix())
assert len(I)==8
D=1000
M0=C*S.diag(*[D if e in I or e==16 else 1 for e in range(17)])*C.T
Ci=C[:,I]
@lru_cache(None)
def N(O):
 M=M0-sum((D*C[:,e]*C[:,e].T for e in O),S.zeros(8))
 # integer-scaled cycle precision
 return Ci.T*(M.inv()*M.det())*Ci

from itertools import product
def times(P,Q):
 out={}
 for a,p in P.items():
  for b,q in Q.items():
   k=tuple(x+y for x,y in zip(a,b));out[k]=out.get(k,0)+p*q
 return out
A3=[E.index((0,8)),E.index((1,2)),E.index((2,3)),E.index((5,6))]
Mbits={}
for bits in product([0,1],repeat=4):
 O=tuple(sorted(e for e,b in zip(A3,bits) if not b))
 Mbits[bits]=N(O)
F={}
for bits in Mbits:
 F[bits]=sum(((-1)**sum(b-k for b,k in zip(bits,K))*v for K,v in Mbits.items() if all(k<=b for k,b in zip(K,bits))),S.zeros(8))
@lru_cache(None)
def h(R):
 if not R:return {(0,0,0,0):1}
 j,*Q=R;out={}
 for l,k in enumerate(Q):
  z=times({b:m[j,k] for b,m in F.items() if m[j,k]},h(tuple(Q[:l]+Q[l+1:])))
  for b,v in z.items():out[b]=out.get(b,0)+v
 return {k:v for k,v in out.items() if v}
H=h(tuple(range(8)))

def val(k,l):
 mz=M0-D*(C[:,A3[0]]*C[:,A3[0]].T+C[:,A3[1]]*C[:,A3[1]].T)+(k-1)*D*C[:,A3[2]]*C[:,A3[2]].T+(l-1)*D*C[:,A3[3]]*C[:,A3[3]].T
 wx=D*C[:,A3[0]]*C[:,A3[0]].T;wy=D*C[:,A3[1]]*C[:,A3[1]].T
 a=mz.det();b=(mz+wx).det()-a;c=(mz+wy).det()-a
 d=(mz+wx+wy).det()-a-b-c
 ell=D*a*(C[:,A3[0]].T*mz.inv()*C[:,A3[1]])[0]
 assert b*c-a*d==ell**2
 return a,b,c,d,ell

A=val(0,0);Z=tuple(y-x for x,y in zip(A,val(1,0)));W=tuple(y-x for x,y in zip(A,val(0,1)));ZW=tuple(y-x-i-j for x,i,j,y in zip(A,Z,W,val(1,1)))
print('Hsigns',len(H),sum(1 for v in H.values() if v>0),sum(1 for v in H.values() if v<0))
forms=[(A[0],W[0]),(Z[0],ZW[0]),(A[3],W[3]),(Z[3],ZW[3])]
assert len({-S.Rational(a,b) for a,b in forms})==4
print('a0,a1,d0,d1 as (intercept,slope)',forms)
print('L terms',A[4],Z[4],W[4],ZW[4])

corn=[]
for k in product([0,1],repeat=3):
 i,j,l=k; idx=(i+2*j)
 aa=A[idx]+l*Z[idx];bb=W[idx]+l*ZW[idx]
 assert aa>0 and bb>0
 w0=-S.Rational(aa,bb)
 hn=sum(H.get(tuple([3*v for v in k]+[q]),0)*w0**q for q in range(4))
 corn.append((k,w0,S.sign(hn)))
print('compact roots order',sorted(corn,key=lambda k:k[1],reverse=True))

from math import comb,factorial,prod
P=1000003
def rat(v):
 q=S.Rational(v);return int(q.p)*pow(int(q.q),-1,P)%P
def polymul(F,G,d):
 out={}
 for x,a in F.items():
  for y,b in G.items():
   p=tuple(i+j for i,j in zip(x,y))
   if sum(p)<=d:out[p]=(out.get(p,0)+a*b)%P
 return out
def add(F,G,s=1):
 for x,c in G.items():F[x]=(F.get(x,0)+s*c)%P
def polyscale(F,s):return {x:c*s%P for x,c in F.items()}
def bern(e):
 return { (i,):(-1)**(i-e)*comb(3-e,i-e) for i in range(e,4)}
def poch(a,k):
 return S.prod(a+j for j in range(k))
for corner,R in [((0,0,1),2),((1,1,1),1)]:
 root=next(w for k,w,sg in corn if k==corner)
 qcube={}
 for bits in product((0,1),repeat=3):
  i,j,k=[a^b for a,b in zip(bits,corner)]; idx=i+2*j
  qcube[bits]=rat(A[idx]+k*Z[idx]+root*(W[idx]+k*ZW[idx]))
 q={b:sum((-1)**sum(i-j for i,j in zip(b,k))*v for k,v in qcube.items() if all(i<=j for i,j in zip(k,b)))%P for b in qcube}
 assert q[(0,0,0)]==0
 l=[q[tuple(int(i==j) for i in range(3))] for j in range(3)]
 qhigh={k:v for k,v in q.items() if sum(k)>=2}
 F={}
 for a,v in H.items():
  hp=rat(v)*pow(rat(root),a[3],P)%P
  li=[bern(a[i] if b==0 else 3-a[i]) for i,b in enumerate(corner)]
  for term in product(*[list(q.items()) for q in li]):
   bits=tuple(k[0] for k,b in term)
   if sum(bits)<=R:F[bits]=(F.get(bits,0)+hp*prod(v for b,v in term))%P
 width={}
 for i,b in enumerate(corner):
  if b==0:
   g={tuple(k if i==j else 0 for j in range(3)):rat((-1)**k*S.binomial(S.Rational(1,2),k)) for k in range(R+1)}
   F=polymul(F,g,R)
 ans=0
 Qp={(0,0,0):1}
 for k in range(R+1):
  top=polymul(F,Qp,R+k)
  for v,c in top.items():
   if sum(v)!=R+k:continue
   t=1
   for i,j in enumerate(v):
    t=t*rat(poch(S.Rational(2+corner[i],2),j))*pow(l[i],-j,P)%P
   ans=(ans+c*t*(-1)**k*pow(factorial(k),-1,P))%P
  Qp=polymul(Qp,qhigh,2*R)
 print('log residue',corner,R,ans)
 assert ans!=0

```

Independent exact replay verified eight distinct corner thresholds, nonzero corner numerators, and residues `748835` and `588185` modulo `1000003`. Use `PYTHONPATH=code` from the checkout root.
