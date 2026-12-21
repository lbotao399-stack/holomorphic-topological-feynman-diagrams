# Chebyshev localization with scaled Gaussian bounds for a complete six-loop mark

This concerns the existing strictly primitive six-loop fixed-source complete graph, not the eight-loop four-time slice. It further reduces the explicit nonzero full-current polynomial degree bound to 4·10^65, still a conservative existence degree rather than a practical or minimal degree. Neither its numerical period nor bare nonvanishing is asserted.

**Normalized envelope.** Use the fixed balanced source, six internal current coordinates x and one-sided orthant with signs s=(+,+,+,−,−,+) from the input and normalization appendix below. On the section 0≤s_i x_i≤10^(-5), the stated matrix bounds are B≥cI with c=10^(-6), ‖B‖<10, A_i≥e_i e_iᵀ and ‖A_i‖<2, all current derivatives of B,A_i bounded by 10^3. Let original internal times be t_i and put t_i=c u_i, Mhat=M/c=Bhat+Σ_i u_i A_i with Bhat=B/c. In the exact signed coarea density (det M)^(-1/2)E det[A_i X]dt, take X=c^(-1/2) Z with Z∼N(0,Mhat^(-1)). The factors c^(-3) from determinant, c^(-3) from six columns and c^6 from dt cancel exactly. Hence the signed density is (det Mhat)^(-1/2)E det[A_i Z]du, with no dropped scale factor. Mhat≥I+diag(u_i).

Let r=max_i u_i and E0=(1+r)^(-1/2)∏(1+u_i)^(-1). For a standard six-dimensional Gaussian the L^14 root of its Euclidean norm is <3.4: its fourteenth moment is the exact product 6·8·10·12·14·16·18. Thus the L^7 roots of A_i Z are <10/(1+u_i)^(1/2), since their covariance operator norm is at most min(4,2/u_i)≤8/(1+u_i). For Bhat Z, the covariance is at most Bhat itself by Mhat≥Bhat, giving L^7 root <11000. Their current derivative column bounds are <3500 (A_i′Z) and <3.5·10^9 (Bhat′Z). Finally the L^7 moment of the quadratic factor ZᵀMhat′Z is <1.2·10^10(1+r), since the operator-relative derivative norm is ≤10^9+6·10^3 r and the L^14 Gaussian root is <3.4.

At r≥1 replace the maximal column before differentiation by −Bhat Z/r via the symmetric Gaussian IBP. The unnormalized Gaussian derivative formula differentiates the polynomial and subtracts half the polynomial times ZᵀMhat′Z, with determinant and Gaussian-density normalizations canceling exactly in this formula. Hadamard/Hölder and determinant factor ≤∏(1+u_i)^(-1/2) yield |Dhat|≤3·10^9 E0: the maximal column ratio relative to E0 is (1+r)/r≤2, and 2·11000·10^5=2.2·10^9. The derivative bound |∂Dhat|≤2·10^19(1+r)E0 follows from one quadratic-factor term <(1/2)(2.2·10^9)(1.2·10^10)=1.32·10^19, one Bhat′-column term <7·10^14, and at most five A_i′-column terms each <(2·11000·3500·10^4)√(1+r)≤7.7·10^11(1+r), all after division by E0. For r<1 the unreplaced determinant gives smaller bounds. This confirms the scaled derivative envelope with explicit normalization and no cutoff-dependent hidden factors.

Put h=10^(-60), R=h^(-1). On the current box 0≤s_i x_i≤h, the whole integrated coarea density differs from its exact cut value by at most
6 h (2·10^19)·12√(1+R) log^5(1+R) + 2(3·10^9)·12(1+R)^(-1/2)(log(1+R)+10)^5.
The first bound uses the maximum sector integral of (1+r)E0 up to R, the second uses both tails and the exact polynomial bound for the log-weighted R^(-1/2) tail. With √(1+R)<1.001·10^30 and log(1+R)<141, this is <82. The cut magnitude >100 was proved by the exact Gaussian sign moment, so the whole h-box retains constant sign and absolute density >1.

**Chebyshev filter.** Put x*=s h/2, y=||x−x*||², L=1024, a=h²/4 and t(y)=(L+a−2y)/(L−a). On the global current support [-8,8]^6 we have y≤L. Outside the h-box, y≥a, hence t(y)∈[-1,1]. With N=10^65 define the nonnegative rational polynomial
P(x)=[T_N(t(y))/T_N(t(0))]^2,
where T_N is the ordinary Chebyshev polynomial with integer coefficients, given constructively by the standard three-term recurrence. Its degree is ≤4N. At y=0, arcosh t(0)=2 artanh√(a/L)≥h/32. Therefore outside the sign-controlled cube, P≤4 exp(-6250)<10^(-1874). On the inner cube |x_i−x*_i|≤h/16 one has y≤3h²/128. Since the arcosh derivative magnitude is exactly 1/√[(a−y)(L−y)], the arcosh drop from zero to this inner point is <h/512 (use (a−y)>h²/5 and L−y>1000). The cosh bounds give P≥(1/4)exp(-Nh/256)>10^(-197). The inner volume (h/8)^6>10^(-366), so the fixed-sign contribution is >10^(-563). The complete absolute mass <10^40 from the earlier sector proof makes outside error <10^(-1834). Hence the fully integrated physical period of this explicit mark is nonzero.

**Delimiting optimality.** For any radial polynomial q(y) of degree d with q(0)=1 and uniform |q(y)|≤ε on [a,L], the Chebyshev extremal inequality gives 1≤ε|T_d(t(0))|≤ε exp(d arcosh t(0)). Thus d must scale at least h^(-1) log(1/ε) when this specific uniform radial exterior criterion is imposed, since arcosh t(0) is between constant multiples of h. This is an optimality statement for the decay scale of this filter class only. It is not a lower bound on the degree of any actual nonzero physical mark, which might exploit signed cancellations or a different localization.


---

# Standalone six-loop Chebyshev certificate: public conventions and exact scalar dependencies

This is a self-contained reference sheet for the explicit complete nonzero Chebyshev-marked six-loop period. It states every constant needed by the filter proof and includes a portable Python standard-library replay. No private dependency is required to use the formulas. The public repository convention is the H=T=1 signed exterior Pfaffian/current density; graph incidence and cycle bases can be obtained from [pinned graph.py](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/a2a2f09724735498075b8050a9ec0b02d33f87c7/code/htk/graph.py) and the odd Gaussian/Pfaffian convention from [pinned topological_polynomial.py](https://github.com/lbotao399-stack/holomorphic-topological-feynman-diagrams/blob/a2a2f09724735498075b8050a9ec0b02d33f87c7/code/htk/topological_polynomial.py). For clarity the mathematical convention needed here is repeated below. No priority or bare amplitude claim.

**Input and normalization.** Vertex set 0,...,7, original cut A={0,1,2,3}, internal edges in order S=(01,12,23,56,67,47), crossing edges R=(04,15,35,06,26,17) and b=34. Orient S as displayed and T=R+b from A to its complement. Chart t_b=1. The physical coefficient used below is divided by its common nonzero factor (-1/2)^3 (and any route-specific heat normalization). In this convention, for each complementary pair of chart edge sets I,J with |I|=|J|=6, a term of the chart density is the wedge shuffle sign times det C_I det C_J times Haf((CᵀM⁻¹C)_I) ∏_{e∈J} y_e U^(-3/2), where C is an integral cycle basis, M=C diag(t) Cᵀ, U=det M and y the oriented electrical current solving B_incᵀ y=λ and C diag(t)y=0. Changing the cycle basis leaves the paired normalization unchanged. The marked value is its integral against a polynomial in the original y_e. Nonvanishing is invariant under restoring the common factor.

**Exact cut geometry and source.** T is a spanning tree; S forms one tree on A and one on Ac. T-b has components X={0,2,4,6}, Y={1,3,5,7}; every S edge straddles X/Y. Choose the chord basis C_S=I, with the T-path backflow opposite each S chord. Then C_b coordinates in this orientation are (1,−1,1,−1,1,1). Put t_e=1/1000 on R and make potentials differ by 1/1000 from A to Ac. This gives y_R=1, y_b=1/1000, y_S=0 and balanced source λ=(2,2,1,1001/1000,−1001/1000,−2,−2,−1), independent of t_S. In chart b, x=y_S is a six-dimensional affine coordinate on conserved currents. The invertible C_R block has integral inverse entries in {0,±1}: both T and S+b are spanning trees, or verify directly below. On the cut fibre x=0 the actual signed integrand uses exactly one exterior term. The coarea inverse Jacobian is U/∏|y_R| since ∂x/∂t_R=−M⁻¹ C_R diag(y_R). It cancels the holomorphic current magnitudes and leaves, up to one orientation sign fixed throughout, the integrated cut density
J(B)=∫ Haf[(B+diag t_S)⁻¹]/√det(B+diag t_S) dt_S,
B=C_T diag(t_T)C_Tᵀ.

**Cut magnitude.** For n even and B positive, the identity J(B)=(2π)^(n/2) i^n E∏sgn Z_i, Z∼N(0,B), follows by Gaussian Wick integration of ∏X_i and the one-dimensional Fourier identity ∫ e^(−ε x²/2) sin(zx)/x dx=π erf(z/√(2ε)). For rigor integrate all t_S to a finite common cap R first; this gives factors 2(1−e^(−Rx_i²/2))/x_i. Insert Gaussian damping e^(−ε|x|²/2), express the remaining covariance Gaussian as E e^(iZ·x), then use product erf differences. Send ε→0 first then R→∞ by bounded Gaussian convergence. Absolute t convergence follows from M=diag(t_i+c)+(B−cI) for c≤λ_min(B): the resolvent identity gives every offdiagonal M⁻¹_ij bounded by const/[(t_i+c)(t_j+c)], while det M≥∏(t_i+c). In this graph B=vvᵀ+δW, v=C_b, δ=1/1000, and each W_ii≤6. Writing Z_i=v_i U+√δ V_i with independent noise, planar rotation gives disagreement probability ≤arctan√(6δ)/π with v_i sign U. Union bound changes the sign moment relative to ∏v_i by less than (12/π)√(.006)<1/2. Thus |J|>(2π)^3/2>100 in the divided normalization.

**Neighbor matrix bounds without hidden constants.** Near x=0 one has y_T=y_T(0)+C_Tᵀ x; derivatives are bounded by 1. For |x_i|≤10^(-5), all y_R∈[1/2,2] and y_b∈[1/2000,1/500]. The path between the ends of e∈R in S+b gives t_e=(y_b+Σ_i ε_ei t_i x_i)/y_e. The path signs ε_ei∈{0,s_i} with s=(+,+,+,−,−,+), exact replay below, so all affine slopes in t_S are nonnegative on this orthant. Their intercepts y_b/y_e lie in [1/4000,1/250]. Write M=B_x+Σ t_i A_i with B_x=C_b C_bᵀ+Σ_{e∈R}(y_b/y_e)C_e C_eᵀ and A_i=e_i e_iᵀ+Σ_{e∈R}(ε_ei x_i/y_e)C_e C_eᵀ. Then
B_x≥(1/4000) C_R C_Rᵀ≥I/144000≥10^(-6) I,
‖B_x‖≤6+36/250<10,   e_i e_iᵀ≤A_i, ‖A_i‖≤1+72/10^5<2.
The first bound uses ‖C_R⁻¹‖≤6. Each scalar quotient derivative is <3 by the displayed y intervals and derivative ≤1, hence the matrix derivative is at most 6·6·3<1000. The same full coarea density (including all exterior terms at nearby x) is (det M)^(-1/2) E det[A_i X] up to the fixed sign. This identity comes from restricting the Gaussian top differential rows C_e(C_eᵀX)dt_e to the affine fibre, and differentiated stationarity turning the holomorphic rows into −M dx, supplying the U used above.

**Global absolute mass.** Every proper induced k-vertex set for k=2,...,7 has at most (1,2,4,6,8,10) edges respectively, exact check below. It follows that for every nonempty proper edge set P, |P|<2 rank_graph(P), by summing over components, with the spanning case |P|≤12<14. Independent max-edge charts are valid since the radial contraction of the hol row is zero by stationarity, and the Gaussian averaged top radial contraction vanishes by symmetric integration by parts (one column M X paired with symmetric matrices in other determinant columns). The whole measure is homogeneous of degree zero including the volume wedge. In a max chart, subdivide into 12! ordered sectors with multiplicative ratio coordinates, and use the greedy spanning tree's cotree monomial for U; prefix exponent is h(P)=|P|−rank(P). Each surviving top set is a tree of G/b, hence a forest in G; its covariance and hafnian are bounded by (6−1)!! times ∏_{e∈I}t_e^(-1/2) from M≥t_eC_eC_eᵀ. Thus the ratio integration slack is |P|−3h(P)/2−|I∩P|/2≥rank(P)−|P|/2≥1/2. All hol currents have modulus <8: positive edge-flow orientation down voltage gives an acyclic path decomposition whose total flow is at most Σ λ_+<8. Therefore the total unmarked absolute chart mass in this normalization is no more than
13·12!·binom(12,6)·15·8^6·2^12 = 92670907632228237312000 < 10^40.
In particular the same bound controls any mark bounded by one, including the normalized Chebyshev filter outside its localization box.

**How to finish the mark.** Rescale internal times t_i=10^(-6) u_i and the Gaussian to cancel all scalar factors as described by the displayed coarea formula. Mhat≥I+diag u; the standard six-dimensional Gaussian L14 root is <3.4 (checked exactly below). Max-column symmetric IBP gives a density envelope 3·10^9 E0 and current derivative envelope 2·10^19(1+r)E0, where r=max u_i and E0=(1+r)^(-1/2)∏(1+u_i)^(-1). Constants follow from moment roots <10/√(1+u_i) for A_iZ, <11000 for scaled B_xZ, <3500 and <3.5·10^9 for their derivative columns, and quadratic derivative moment <1.2·10^10(1+r). On x cube 0≤s_i x_i≤h=10^(-60), split the t-integral at r=h⁻¹ and use the maximum-sector tail: the difference from the cut is less than 82, hence density magnitude >1. Explicitly, the finite-radius difference is at most 72h·(2·10^19)√(1+h⁻¹)log^5(1+h⁻¹), less than 81, and both omitted tails are <1. Set x*=s h/2, d=||x−x*||², L=1024, a=h²/4, T=(L+a−2d)/(L−a), and mark P=[Chebyshev_N(T)/Chebyshev_N(T at d=0)]² for N=10^65. Degree ≤4·10^65. The usual Chebyshev outside bound is 4e^(-6250); on the inner cube |x−x*|∞≤h/16 it is bounded below by e^(-10^5/256)/4. Those estimates come from arcosh((L+a)/(L−a))=2 artanh√(a/L) and |d arcosh(T)/dd|=1/√[(a−d)(L−d)]. Inner volume and the global absolute bound above then certify nonzero complete signed integration.

Portable exact scalar replay, Python standard library only (no project package needed):

```python
from fractions import Fraction as F
from itertools import combinations
from math import factorial,comb
V=tuple(range(8)); A={0,1,2,3}; b=(3,4)
S=((0,1),(1,2),(2,3),(5,6),(6,7),(4,7))
R=((0,4),(1,5),(3,5),(0,6),(2,6),(1,7))
T=R+(b,); E=S+T
def path(E,a,b):
 def go(v,p):
  if v==b:return ()
  for i,j in E:
   w=j if v==i else i if v==j else None
   if w is None or w==p:continue
   P=go(w,v)
   if P is not None:return ((v,w),)+P
  return None
 return go(a,None)
def cross(E,S):
 return [[int(e in path(E,*r))-int(e[::-1] in path(E,*r)) for r in S] for e in E]
# Verify using an independent connectivity closure, including forests.
def comp(E):
 p={i:i for i in V}
 def r(i):
  while p[i]!=i:i=p[i]
  return i
 for i,j in E:p[r(i)]=r(j)
 return {frozenset(v for v in V if r(v)==k) for k in set(r(i) for i in V)}
assert len(comp(T))==1 and len(T)==7
assert comp(S)=={frozenset(A),frozenset(set(V)-A)}
X={0,2,4,6};assert comp(R)=={frozenset(X),frozenset(set(V)-X)}
assert all((u in X)!=(v in X) for u,v in S)
maxima=[max(sum(u in U and v in U for u,v in E) for U in combinations(V,k)) for k in range(2,8)]
assert maxima==[1,2,4,6,8,10]
delta=F(1,1000)
lam=[F(0)]*8
for u,v in T:
 y=delta if (u,v)==b else 1
 assert u in A and v not in A
 lam[u]+=y;lam[v]-=y
assert lam==list(map(F,[2,2,1,F(1001,1000),F(-1001,1000),-2,-2,-1]))
assert sum(x for x in lam if x>0)<8
# C_R transposed is signed incidence of T-paths for S chords; a sign makes C_S=I.
CP=cross(T,S)
C=[[ -CP[j][i] for j in range(7)] for i in range(6)]
assert all(abs(row[-1])==1 for row in C)
CR=[row[:-1] for row in C]
def inv(M):
 n=len(M);a=[[F(x) for x in r]+[F(i==j) for j in range(n)] for i,r in enumerate(M)]
 for j in range(n):
  k=next(i for i in range(j,n) if a[i][j]);a[k],a[j]=a[j],a[k]
  v=a[j][j];a[j]=[x/v for x in a[j]]
  for i in range(n):
   if i!=j:
    v=a[i][j];a[i]=[x-v*y for x,y in zip(a[i],a[j])]
 return [r[n:] for r in a]
CRi=inv(CR)
assert all(i in (-1,0,1) for r in CRi for i in r)
sign=(1,1,1,-1,-1,1)
for e in R:
 P=path(S+(b,),*e)
 assert all((int(k in P)-int(k[::-1] in P))*s in (0,1) for k,s in zip(S,sign))
m=13*factorial(12)*comb(12,6)*15*8**6*2**12
assert m<10**40
assert F(1,4000)/36>F(1,10**6)
assert 6+F(36,250)<10 and 1+F(72,10**5)<2 and 6*6*3<1000
assert 6*delta < F(2,25)**2 and 4*F(2,25)<F(1,2)
assert 6*8*10*12*14*16*18 < F(17,5)**14
assert 72*2*10**19*F(1001,1000)*F(1,10**30)*141**5 < 81
print('maxima',maxima,'lambda',lam,'kernel column',tuple(row[-1] for row in C),'mass bound',m)

```


Independent exact replay reproduced the strict induced-edge maxima, current source, cycle-column signs, and absolute mass bound.
