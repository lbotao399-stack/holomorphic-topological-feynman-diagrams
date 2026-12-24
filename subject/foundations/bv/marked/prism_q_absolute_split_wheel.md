# Absolute split-wheel chart for q (selected rung 25)

Canonical prism and normalization as in the other master notes. Select rung 25 at positive heat time and use test T=(z₀−z₂)² z₄² with vertex 5 anchored. Its independent exact affine row is [0,0,2/3] in (particular,u,v), equal to +2q. The edge 25 index is 5 (zero based), so the normalized radial mark sign is negative.

Use hub separation D=x₂ and four rim/spoke vectors in cyclic order X=(x₀−D,x₁−D,x₄,x₃). Original vertex 5 is the second hub, anchored at zero. Write rim coordinates X_i=(z_i,u_i) *within this chart only*, D=(Z,U), C_ij=u_i bar(z_j)−u_j bar(z_i), B_i=U bar(z_i)−bar(Z)u_i, v=X₁−X₂, w=X₀−X₃. The relative test equals z₀²z₂² in this chart. The active four-cycle starts on the top layer, crosses to the bottom at edge (1,2), traverses bottom, and returns through (3,0). Define
  P(D)=(C₁₂+B₁)(C₃₀−B₃)−(C₁₂+B₂)(C₃₀−B₀).
It has degree ≤2 in the real components of D and vanishes at D=0,−v,−w. The latter vanish because the corresponding cross-edge row is zero when its displacement is zero.

The normalized value q is the ordinary absolutely convergent integral
  q = −1/(1024π⁵) ∫_{S¹⁴} [ z₀²z₂² C₀₁ C₂₃ P(D) /
      (|D|³ |D+v|³ |D+w|³ |X₀−X₁|³ |X₂−X₃|³ ∏_{i=0}^3 |X_i|³) ] dσ.
Here S¹⁴ is the Euclidean unit sphere in (D,X₀,…,X₃), and chart order does not change the paired anti orientation. The proof also permits ordinary homogeneous projective radial gauges.

## Derivation and absolute bounds
The selected mark saturates the two anti directions of D. The four spoke one-forms supply one anti form at each of four rim sites. Modulo each spoke row, the four cycle rows are evaluated on the remaining local Euler vectors of the spoke displacement. Same-hub cycle rows have scalar incidence coefficients 2C_ij/r³. A cross row has endpoint coefficients 2(C_ij±B_i)/r³ and −2(C_ij±B_j)/r³, where the sign of B switches on the return cross. There are exactly two cycle determinant permutations with opposite signs. The scalar determinant is 16 C₀₁ C₂₃ P(D) divided by the four spoke and four rim distance cubes. Grouping spokes in cycle order and then rims is even relative to the inherited unmarked order. Chart holomorphic Jacobian is +1, marker index 5 gives the minus, each F gives √π/4, the selected heat coefficient is −π^(3/2), holomorphic/anti pairing gives (−2i)^5, and radial ∫r²G_a(rD)dr=1/(4π|D|³). Dividing by the normalization and by the probe pairing factor 2 gives the prefactor displayed.

Ordinary bare power counting after |D|⁻³ substitution has only the isolated mark pair marginal. Every triple containing that rung has at most two edges. Four-sets with a mark and four edges are either a layer triangle plus the opposite marked endpoint, killed by the tested difference on that layer, or the rectangles {2,5,0,3},{2,5,1,4}, killed respectively by z₀−z₂ and z₄. Every five-set contains a tested full layer, supplying a quadratic vanishing factor. Full coincidence is excluded on the sphere. To cure the isolated mark pair without assuming independent disjoint-cluster gains, interpolate the ordinary bound (all bare poles degree two, mark degree three) with the crude polynomial bound P(D)=O(|D|) and all bare poles degree three on a compact shell. A fixed 0<ε<1/9 gains |D|^ε at the mark pair and costs at most 8ε in any other cluster, preserving every other strict margin. Standard nested-shell summation proves absolute convergence and dominated heat/cutoff removal. This argument does not require the explicit numerator cancellation to factor uniformly from an independently close cross edge.

## Weighted trivalent elimination of the hub
For a fixed generic retained shape, the D integral is the scalar three-center star
  ∫ P(D) ∏_{a∈{0,−v,−w}} |D−a|⁻³ dD,
which is absolute: at each individual center the numerator has a first-order zero and at infinity its degree is at most two. It reduces exactly to derivatives of the scalar perimeter potential and its first moment as follows. For noncollinear centers take affine λ_i(D) with Σλ_i=1 and λ_i(a_j)=δij (e.g. by Gram inverse in their span). As P(a_i)=0,
  P(D)=(D−a_i)·∫₀¹∇P(a_i+t(D−a_i))dt.
Thus in λ_i²P one factor λ_i supplies a linear numerator at each of the other two centers, and P supplies a linear numerator at center i times an affine weight. In λ_iλ_j P, assign λ_i to center j, λ_j to center i, and use P at the third center. Summing 1=Σλ_i²+2Σ_{i<j}λ_iλ_j expresses P as a finite sum of products with one displacement numerator at each pole and an affine test. These are the three external derivatives of the scalar I₀/I₁ formulas in the weighted perimeter note. Collinear shapes may use the original integral or the limit of the combined formula; no termwise Gram-singularity integrability is assumed. Fubini after a homogeneous shape radial choice is justified by the absolute full-shell bound. This yields an independent algebraic S¹¹ q representation after stripping the single perimeter π factor.

The same quadratic-vanishing three-center lemma may instead eliminate the two **untested rim vertices** (original 1 and 3) simultaneously, since they are nonadjacent. In each fiber the local numerator has degree≤2 and vanishes at its three isolated poles, by the two-cycle numerator and the ordinary F numerator. This gives another exact compact S⁸ shape chart, but no q evaluation or extra linear relation. The S¹⁴ formula is the primary independent result of this note.

## Direct wedge sign replay
The following reproduces the direct anti determinant comparison (100 random configurations; max absolute discrepancy 2.22e−16 before heat and T):
```python
import numpy as np
E=((0,1),(0,2),(0,3),(1,2),(1,4),(2,5),(3,4),(3,5),(4,5))
def direct(Y):
 n=len(Y);Y=np.concatenate((Y,np.zeros((n,1,3))),axis=1);M=np.zeros((n,10,10),complex)
 k=0
 for i,j in E:
  if (i,j)==(2,5):
   M[:,k,2*i]=1
   M[:,k+1,2*i+1]=1
   k+=2;continue
  d=Y[:,i]-Y[:,j];r=np.linalg.norm(d,axis=1)
  F=np.stack((d[:,2],-2*(d[:,0]-1j*d[:,1])),axis=1)/r[:,None]**3
  if i<5:M[:,k,2*i:2*i+2]+=F
  if j<5:M[:,k,2*j:2*j+2]-=F
  k+=1
 return np.linalg.det(M)
def split(Y):
 D=Y[:,2]; X=np.stack((Y[:,0]-D,Y[:,1]-D,Y[:,4],Y[:,3]),axis=1)
 z=X[:,:,0]+1j*X[:,:,1];u=X[:,:,2];Z=D[:,0]+1j*D[:,1];U=D[:,2]
 B=U[:,None]*np.conj(z)-np.conj(Z)[:,None]*u
 def C(i,j):return u[:,i]*np.conj(z[:,j])-u[:,j]*np.conj(z[:,i])
 P=(C(1,2)+B[:,1])*(C(3,0)-B[:,3])-(C(1,2)+B[:,2])*(C(3,0)-B[:,0])
 D1=X[:,1]-X[:,2]+D; D2=X[:,3]-X[:,0]-D
 R=np.prod(np.linalg.norm(X,axis=2)**3,axis=1)
 R*=np.prod([np.linalg.norm(W,axis=1)**3 for W in (X[:,0]-X[:,1],X[:,2]-X[:,3],D1,D2)],axis=0)
 return 16*C(0,1)*C(2,3)*P/R
Y=np.random.default_rng(55).normal(size=(100,5,3))
a,b=direct(Y),split(Y)
print("split wheel sign",np.max(abs(a-b)),np.max(abs(a+b)),a[:2]/b[:2])
assert np.max(abs(a-b))<1e-12

```
In the final two-untested-site alternative, the common-denominator numerator at one trivalent vertex has degree at most two because the apparent cubic leading term cancels: the two propagators supplying its two fiber anti legs have the same leading fiber vector. Every isolated neighboring pole retains at least one vanishing numerator factor. The two untested sites are nonadjacent, so neither set of three centers depends on the other eliminated variable.
## Gram-free closed quadratic-star evaluation
For any three distinct real centers a_i and any polynomial P of degree ≤2 with P(a_i)=0, set H=Hess P, h_ij=(a_i−a_j)^T H(a_i−a_j), r_ij=|a_i−a_j|, and L=r₁₂+r₁₃+r₂₃. Then the ordinary absolute fiber integral is
  ∫ P(y) ∏_i|y−a_i|⁻³ dy
    = [2π/(L r₁₂ r₁₃ r₂₃)] · [tr(H) − ∑_{i<j} h_ij(1/(r_ij L)+1/r_ij²)].
This holds also for distinct collinear centers by continuity; no Gram inverse or auxiliary linear systems are needed.

Proof: for Schwinger simplex variable α with U=∑α_iα_j r_ij², Gaussian mean μ=∑α_i a_i satisfies P(μ)=−½∑α_iα_j h_ij and E[P]=P(μ)+tr(H)/(4w) at scale w. The three Schwinger prefactors and Gaussian integral give factor 8, with scale measure w²dw. Therefore the integral is 8∫sqrt(α₁α₂α₃)[2P(μ)/U³+tr(H)/(4U²)]dα. Put B=∫sqrt(α₁α₂α₃)/U² dα. This gives 4∑h_ij∂_{s_ij} B+2tr(H)B. The scalar Coulomb perimeter potential F=−4π log L has second derivatives that give B=∂₁₂∂₁₃F+∂₁₂∂₂₃F+∂₁₃∂₂₃F: the three factors of α along with Σα=1 convert the simplex base density ∏α_i^(-1/2) into sqrt(∏α_i). Explicit differentiation gives B=π/(L r₁₂ r₁₃ r₂₃). One more squared-length derivative proves the expression. The exchange is absolute before Gaussian averaging since P has first-order zeros at each pole and at most quadratic growth; the scale/simplex differentiated formulas converge for separated centers.

For the split wheel take the three pole centers 0,−v,−w, and let s=X₀−X₁, t=X₂−X₃. Write C(a,b)=u_a bar(z_b)−u_b bar(z_a). The quadratic part is P₂(D)=B₀B₂−B₁B₃. The Hessian invariants are
  tr(H)=2[bar(z₀)bar(z₂)−bar(z₁)bar(z₃)],
  h_v=2 C(v,w) C₁₂,
  h_w=−2 C(v,w) C₃₀,
  h_{v−w}=−2 C(v,w) C(s,t).
The second line uses P(−v)=P(−w)=0; the last follows directly from P₂(v−w). Thus a single explicit absolutely integrable S¹¹ shape integral follows from the split-wheel formula by replacing the D-star denominator/numerator with the bracket above. Its prefactor is −1/(512π⁴) if the factor 2π is removed from the star result. This is exact and much shorter than the barycentric reduction, but does not evaluate the remaining shape integral.

Independent direct Schwinger check on eight generic real quadratic numerators and distinct centers, using six ordered simplex sectors and deterministic Gauss quadrature, max absolute discrepancy 3.54e−14 (not used to identify the formula):
```python
import numpy as np
from math import pi
from itertools import permutations
from numpy.polynomial.legendre import leggauss
g=np.random.default_rng(220)
def run(A,H):
 b=np.linalg.lstsq(A[1:]-A[0],-.5*(np.einsum("ai,ij,aj->a",A[1:],H,A[1:])-A[0]@H@A[0]),rcond=None)[0]
 c=-.5*A[0]@H@A[0]-A[0]@b
 def P(x):return .5*np.einsum("...i,ij,...j->...",x,H,x)+x@b+c
 assert np.max(abs(P(A)))<1e-12
 order=((0,1),(0,2),(1,2));D=A[:,None]-A[None,:]
 rr=np.linalg.norm(D,axis=2);r=np.array([rr[i,j] for i,j in order])
 h=np.array([D[i,j]@H@D[i,j] for i,j in order])
 B=pi/(r.sum()*np.prod(r))
 pred=2*B*(np.trace(H)-np.sum(h*(1/r/r.sum()+1/r**2)))
 X,w=leggauss(120);X=(X+1)/2;w=w/2
 rho=X[:,None]; zz=X[None,:]
 pp=np.broadcast_arrays(np.ones_like(rho),rho,rho*zz**2)
 total=1+rho+rho*zz**2
 I=0.
 for pm in permutations(range(3)):
  a=np.stack([pp[j]/total for j in pm],axis=-1)
  U=.5*np.einsum("...i,ij,...j",a,rr**2,a)
  z=a@A
  I+=np.sum(8*np.sqrt(np.prod(a,axis=-1))*(2*P(z)/U**3+np.trace(H)/(4*U**2))*2*rho*zz/total**3*w[:,None]*w[None,:])
 return pred,I
for _ in range(8):
 A=g.normal(size=(3,3));H=g.normal(size=(3,3));H=(H+H.T)/2
 x,y=run(A,H)
 print(x,y,abs(x-y))
 assert abs(x-y)<2e-10

```
## Linear moment of the quadratic-vanishing star
Let c_in be the triangle incenter (weighted center with opposite side-length weights), Λ a linear functional, I(P) the unweighted formula above, and B=π/(L∏r). A similarly compact exact formula is
  ∫ Λ(y)P(y)∏r_i⁻³ dy
   = Λ(c_in) I(P) + 2B Σ_e h_e[Λ(a_opp(e))−Λ(c_in)]/(r_e L) + 4B Λ(∇P(c_in)).
This is absolute for distinct centers (numerator cubic at infinity, simple pole suppression at each center), and continuous for distinct collinear limits. To prove it, Gaussian averaging of ΛP adds the covariance term [Λ(μ)tr H+2Λ(∇P(μ))]/(4w). The simplex integral B_Λ=∫sqrt(α₁α₂α₃) Λ(μ)/U² is the sum of the three distinct mixed squared-length derivatives of I₁. In the weighted perimeter formula for I₁, M₁=∑ r_e(Λ(a_i)+Λ(a_j))/L and Λ(c_in)=Q−M₁. Differentiation gives exactly B_Λ=BΛ(c_in). The first term and the derivative of this equality give the first two summands, and linear averaging of ∇P gives the last. Independent direct Schwinger simplex quadrature on eight generic cases agrees to 4.09×10⁻¹⁴ max.
```python
import numpy as np
from math import pi
from itertools import permutations
from numpy.polynomial.legendre import leggauss
g=np.random.default_rng(220)
def run(A,H,e):
 b=np.linalg.lstsq(A[1:]-A[0],-.5*(np.einsum("ai,ij,aj->a",A[1:],H,A[1:])-A[0]@H@A[0]),rcond=None)[0]
 c=-.5*A[0]@H@A[0]-A[0]@b
 def P(x):return .5*np.einsum("...i,ij,...j->...",x,H,x)+x@b+c
 assert np.max(abs(P(A)))<1e-12
 order=((0,1),(0,2),(1,2));D=A[:,None]-A[None,:]
 rr=np.linalg.norm(D,axis=2);r=np.array([rr[i,j] for i,j in order])
 h=np.array([D[i,j]@H@D[i,j] for i,j in order])
 B=pi/(r.sum()*np.prod(r))
 pred0=2*B*(np.trace(H)-np.sum(h*(1/r/r.sum()+1/r**2)))
 ic=np.array([r[2],r[1],r[0]])@A/r.sum()
 pred=ic@e*pred0+2*B*np.sum(h*((A[[2,1,0]]-ic)@e)/(r*r.sum()))+4*B*((H@ic+b)@e)
 X,w=leggauss(120);X=(X+1)/2;w=w/2
 rho=X[:,None]; zz=X[None,:]
 pp=np.broadcast_arrays(np.ones_like(rho),rho,rho*zz**2)
 total=1+rho+rho*zz**2
 I=0.
 for pm in permutations(range(3)):
  a=np.stack([pp[j]/total for j in pm],axis=-1)
  U=.5*np.einsum("...i,ij,...j",a,rr**2,a)
  z=a@A
  I+=np.sum(8*np.sqrt(np.prod(a,axis=-1))*(2*(z@e)*P(z)/U**3+((z@e)*np.trace(H)+2*(z@H+b)@e)/(4*U**2))*2*rho*zz/total**3*w[:,None]*w[None,:])
 return pred,I
for _ in range(8):
 A=g.normal(size=(3,3));H=g.normal(size=(3,3));H=(H+H.T)/2
 x,y=run(A,H,g.normal(size=3))
 print(x,y,abs(x-y))
 assert abs(x-y)<2e-10

```
## Implemented exact two-star S⁸ chart and compact STF projection
Keep A=x₀,D=x₂,B=x₄, and integrate untested x₁ with centers (A,D,B) and untested x₃ with centers (A,B,0), in their inherited edge orders. Let L(x)=(u,−2bar z) be the fixed complex 2×3 linear map and J₂=[[0,1],[-1,0]]. For a star's centers a_i, use M=I−∑_e (1/(r_eL_perim)+1/r_e²)d_e d_eᵀ with d_e the corresponding center difference. Its integrated star one-form divided by 4π has coefficient at neighbor i
  (−1)^(i+1) (L M Lᵀ) J₂ L(a_j−a_k) / (L_perim∏r_e), j,k in inherited order.
The quadratic part of its numerator is (−1)^(i+1)L(y) det(Ly,L(a_j−a_k)), so this is a direct application of the Gram-free formula above. This matches the negative of the independent d³(log perimeter) implementation to 9.2×10⁻¹⁶ on two star charts ×80 shapes.

Stack outer anti rows (star1,star3,F_{A−D},F_B,dbar D,du_D). The bare-edge regrouping from canonical prism to these two stars, two ordinary edges and mark is odd (bare index order [0,3,4,2,5,6,1,7]); the rung mark index is also odd. With the two 4π factors stripped from the star rows and q probe pairing +2q, the exact S⁸ formula is
  q = +1/(1024π³) ∫_{S⁸} (z_A−z_D)² z_B² det(rows) / |D|³ dσ.
This also gives π³q as a real Kontsevich–Zagier period (stronger than the one-star π⁴ statement), without fixing q's arithmetic subtype. Absolute projected chart follows from the prior full-shell and fiber bounds.

For fast exact SO(3) projection the determinant reduces to minus the 2×2 star determinant on complementary Euler directions E_{A−D},E_B, divided by |A−D|³|B|³. A star matrix component contracted with E_R is a pure `bar(e)⊗bar(e)` coefficient: its real symmetric rank-2 tensor, with the same slot sign, is built from Sym(R⊗Q) + Σ_e w_e Sym((d_e×R)⊗(d_e×Q)), Q=a_j−a_k, w_e=1/(r_eL_perim)+1/r_e². The two-rank-2 symmetrized product is projected against STF(A−D,A−D,B,B), with angular factor 16/9. The supplied fast code implements the rank-four projection with trace contractions. It independently matches a deterministic 8×15 rotation cubature to max 1.34×10⁻¹⁵ over 60 general retained configurations. Higher precision scrambled 16-tree QMC produces 2²²-run estimates 0.0114975081, 0.0114925079, 0.0114800892, but these are exploratory and are neither a certified interval nor an exact identification.

```python
import numpy as np
from math import pi,gamma
from scipy.stats import qmc
from scipy.special import ndtri,gammaincinv,logsumexp,gamma
from itertools import combinations
def star_mod(X,i,j,k):
    N=len(X)
    O=np.zeros((N,3))
    a=(X[:,i] if i>=0 else O)-(X[:,k] if k>=0 else O)
    b=(X[:,j] if j>=0 else O)-(X[:,k] if k>=0 else O)
    ar=np.linalg.norm(a,axis=1);br=np.linalg.norm(b,axis=1);d=np.linalg.norm(a-b,axis=1)
    L=ar+br+d
    za=a[:,0]+1j*a[:,1];zb=b[:,0]+1j*b[:,1]
    J=a[:,2]*np.conj(zb)-b[:,2]*np.conj(za)
    fac=2*J/(ar*br*d*L**2)
    Q=np.zeros((N,6),dtype=complex)
    qa=fac[:,None]*((L+ar)/ar**2)[:,None]*np.stack((a[:,2],-2*np.conj(za)),axis=1)
    qb=fac[:,None]*((L+br)/br**2)[:,None]*np.stack((b[:,2],-2*np.conj(zb)),axis=1)
    qv=2/(ar*br*d*L)
    qa[:,0]-=qv*np.conj(zb)
    qb[:,0]+=qv*np.conj(za)
    if i>=0: Q[:,2*i:2*i+2]+=qa
    if j>=0: Q[:,2*j:2*j+2]+=qb
    if k>=0: Q[:,2*k:2*k+2]-=qa+qb
    return Q

def star(X,ends):
    # X: batch x 3 kept vertices x 3 real coordinates. Root is -1.
    N=len(X); root=np.zeros((N,3))
    P=np.stack([X[:,i,:] if i>=0 else root for i in ends],axis=1)
    R=np.zeros(N)
    G=np.zeros((N,3,2),dtype=complex)
    H=np.zeros((N,3,3,2,2),dtype=complex)
    for i,j in ((0,1),(0,2),(1,2)):
        d=P[:,i]-P[:,j]; r=np.linalg.norm(d,axis=1)
        z=d[:,0]+1j*d[:,1]; u=d[:,2]
        g=np.stack((u/r,-2*np.conj(z)/r),axis=-1)
        G[:,i]+=g;G[:,j]-=g
        R+=r
        h=np.stack((abs(z)**2,2*u*np.conj(z),2*u*np.conj(z),-4*np.conj(z)**2),axis=1).reshape((-1,2,2))/r[:,None,None]**3
        H[:,i,j]=-h;H[:,j,i]=-h
    def d3(i,a,j,b,k,c):
        return 2*G[:,i,a]*G[:,j,b]*G[:,k,c]/R**3-(H[:,i,j,a,b]*G[:,k,c]+H[:,i,k,a,c]*G[:,j,b]+H[:,j,k,b,c]*G[:,i,a])/R**2
    out=np.zeros((N,6),dtype=complex)
    for i,u in enumerate(ends):
        if u<0:continue
        j,k=[v for v in range(3) if v!=i]
        for t in range(2):
            out[:,2*u+t]=(-1)**(i+1)*(d3(i,t,j,0,k,1)-d3(i,t,j,1,k,0))
    return out


LL=np.array([[0,0,1],[-2,2j,0]],complex)
EE=np.array([[0,1],[-1,0]])
def S_fast(X,ends):
    P=np.stack([X[:,i] if i>=0 else np.zeros_like(X[:,0]) for i in ends],axis=1)
    rows=[P[:,0]-P[:,1],P[:,0]-P[:,2],P[:,1]-P[:,2]]
    r=np.stack([np.linalg.norm(v,axis=1) for v in rows],axis=1)
    peri=r.sum(axis=1)
    M=np.broadcast_to(np.eye(3),(len(X),3,3)).copy()
    for j,v in enumerate(rows):
        W=(1/(r[:,j]*peri)+1/r[:,j]**2)
        M-=W[:,None,None]*v[:,:,None]*v[:,None,:]
    K=LL@M@LL.T@EE
    out=np.zeros((len(X),6),complex)
    for i,a in enumerate(ends):
        if a<0:continue
        j,k=[v for v in range(3) if v!=i]
        v=(P[:,j]-P[:,k])@LL.T
        out[:,2*a:2*a+2]=(-1)**(i+1)*np.einsum("bij,bj->bi",K,v)/(peri*np.prod(r,axis=1))[:,None]
    return out
RNG=np.random.default_rng(399)
X=RNG.normal(size=(80,3,3))
for e in ((0,1,2),(0,2,-1)):
 a=S_fast(X,e);b=star(X,e)
 print("STARCHK",np.max(abs(a+b)),np.max(abs(a-b)),flush=True)
 assert np.max(abs(a+b))<2e-13
def density(X):
 x,z,w=X[:,0],X[:,1],X[:,2]
 def ff(A):return (A@LL.T)/np.linalg.norm(A,axis=1)[:,None]**3
 O=np.zeros((len(X),6),complex)
 a,b,c,d,e,f=[O.copy() for _ in range(6)]
 a=S_fast(X,(0,1,2)); b=S_fast(X,(0,2,-1))
 c[:,:2]=ff(x-z);c[:,2:4]=-c[:,:2]
 d[:,4:]=ff(w)
 e[:,2]=1;f[:,3]=1
 T=(x[:,0]-z[:,0]+1j*(x[:,1]-z[:,1]))**2*(w[:,0]+1j*w[:,1])**2
 return T*np.linalg.det(np.stack((a,b,c,d,e,f),axis=1))/np.linalg.norm(z,axis=1)**3

def Sym(a,b):
 return (a[:,:,None]*b[:,None,:]+b[:,:,None]*a[:,None,:])/2
def stat(X,ends,at,R):
 P=np.stack([X[:,i] if i>=0 else np.zeros_like(X[:,0]) for i in ends],axis=1)
 ds=[P[:,0]-P[:,1],P[:,0]-P[:,2],P[:,1]-P[:,2]]
 rr=np.stack([np.linalg.norm(v,axis=1) for v in ds],axis=1); sm=rr.sum(axis=1)
 i=ends.index(at);j,k=[x for x in range(3) if x!=i];Q=P[:,j]-P[:,k]
 T=Sym(R,Q)
 for j,d in enumerate(ds):
    W=(1/(rr[:,j]*sm)+1/rr[:,j]**2)
    T+=W[:,None,None]*Sym(np.cross(d,R),np.cross(d,Q))
 return ((-1)**i*4/(sm*np.prod(rr,axis=1)))[:,None,None]*T
def dot(a,b):return np.sum(a*b,axis=1)
def tr(A):return np.trace(A,axis1=1,axis2=2)
def con(A,B):return np.sum(A*B,axis=(1,2))
def proj(U,V,A,B):
 uu=dot(U,U); vv=dot(V,V); uv=dot(U,V)
 def ab(x,A,y):return np.einsum("bi,bij,bj->b",x,A,y)
 su=(ab(U,A,U)*ab(V,B,V)+ab(V,A,V)*ab(U,B,U)+4*ab(U,A,V)*ab(U,B,V))/6
 ts=(uu[:,None,None]*Sym(V,V)+vv[:,None,None]*Sym(U,U)+4*uv[:,None,None]*Sym(U,V))/6
 tt=(tr(A)[:,None,None]*B+tr(B)[:,None,None]*A+2*(A@B+B@A))/6
 ds=(uu*vv+2*uv**2)/3
 dt=(tr(A)*tr(B)+2*con(A,B))/3
 return su-6/7*con(ts,tt)+3/35*ds*dt
def density_proj(X):
    R=X[:,0]-X[:,1]; B=X[:,2];D=X[:,1]
    a=stat(X,(0,1,2),0,R);b=stat(X,(0,1,2),2,B)
    c=stat(X,(0,2,-1),0,R);d=stat(X,(0,2,-1),2,B)
    return (-16/9)*(proj(R,B,a,d)-proj(R,B,b,c))/(np.linalg.norm(R,axis=1)*np.linalg.norm(B,axis=1)*np.linalg.norm(D,axis=1))**3
cs,ws=np.polynomial.legendre.leggauss(8)
rows=[];wt=[]
for q,w in zip(cs,ws):
    s=np.sqrt(1-q*q)
    for ph in np.arange(15)*2*pi/15:
        u,v=np.cos(ph),np.sin(ph)
        rows.append([[q*u,-v,s*u],[q*v,u,s*v],[-s,0,q]]);wt.append(w/30)
rot=np.array(rows);wt=np.array(wt)
X=RNG.normal(size=(60,3,3))
Xp=np.einsum("bmi,rij->brmj",X,rot).reshape((-1,3,3))
aa=density(Xp).reshape((-1,len(wt)))@wt
bb=density_proj(X)
print("PROJCHK",np.max(abs(aa-bb)),np.max(abs(aa-bb)/(1+abs(bb))),flush=True)
assert np.max(abs(aa-bb)/(1+abs(bb)))<2e-13
match=((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))
inc=np.zeros((len(match),3))
for j,(a,b) in enumerate(match):
    inc[j,a]=1
    if b!=3:inc[j,b]=-1
trees=np.array([T for T in combinations(range(6),3) if abs(np.linalg.det(inc[list(T),:]))>.5])
inv=np.linalg.inv(inc[trees,:])
shape=np.where(trees==4,.50,.7)
scale=gamma(shape.sum(axis=1))/gamma(4.5)*np.prod(gamma(1.5)/gamma(shape),axis=1)
lp=shape-1.5
def check(n,seed,batch=8192):
    totals=0.;tot2=0.;ma=0.
    Q=qmc.Sobol(13,scramble=True,seed=seed).random_base2(n)
    Q=np.clip(Q,1e-14,1-1e-14)
    for low in range(0,len(Q),batch):
        p=Q[low:low+batch]
        t=np.minimum((p[:,12]*len(trees)).astype(int),len(trees)-1)
        W=ndtri(p[:,:9]).reshape((-1,3,3)); G=gammaincinv(shape[t],p[:,9:12]); R=G/G.sum(axis=1)[:,None]
        V=W/np.linalg.norm(W,axis=2)[:,:,None]*np.sqrt(R)[:,:,None]
        X=np.einsum("bkm,bmj->bkj",inv[t],V)
        edge=np.einsum("em,bmi->bei",inc,X)
        Sq=np.sum(edge**2,axis=2)[:,trees]
        ls=np.log(Sq.sum(axis=2))
        logw=np.log(scale)-4.5*ls+np.sum(lp[None,:,:]*(np.log(Sq)-ls[:,:,None]),axis=2)
        w=np.exp(logsumexp(logw,axis=1))/len(trees)
        pre=(2*pi**4.5/gamma(4.5))/(1024*pi**3)
        val=pre*density_proj(X)/w
        totals+=val.sum();tot2+=np.dot(val.real,val.real);ma=max(ma,np.max(np.abs(val)))
    m=totals/len(Q)
    print("QSTAR",n,seed,m,np.sqrt(max(0,tot2/len(Q)-m.real**2)/len(Q)),ma,flush=True)
for n in (16,18,20,22):
 for k in (0,1,2):check(n,k)

```
